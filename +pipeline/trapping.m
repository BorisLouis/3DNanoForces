function data = trapping(data,p)
%TRAPPING finds the trapping events and saves their tables and figures.
%   Adds data.mask, data.events and data.traps. The control in the printed
%   summary is the number of events found by the same search at
%   p.trapControl nm below the interface, where there are no traps.
    for d = 1:numel(data)
        data(d).mask = analysis.trapMask(data(d).tracks,p);
        E            = analysis.findTrapEvents(data(d).tracks,data(d).mask,p);
        E            = analysis.dropStuck(E,data(d),p);
        control      = data(d).tracks;                      %same search away from the interface
        control.z    = control.z+p.trapControl;
        nFalse       = height(analysis.findTrapEvents(control,data(d).mask,p));
        [E,data(d).traps] = analysis.groupTraps(E,p);
        data(d).events    = E;
        writetable(removevars(E,{'firstRow','lastRow'}),[io.outputName(data(d),'trapping_events',p) '.csv']);
        fprintf('%s: %d trapping events (%d seen arriving) in %d traps, %.2f events/s per movie. Control: %d events\n',...
            data(d).info.label,height(E),sum(E.arrival),height(data(d).traps),...
            height(E)/(p.fieldOff-p.fieldOn)/numel(data(d).info.movies),nFalse);
    end
    io.saveFigure(plots.trappingRates(data,p),data,'trapping_rate_cumulative',p);
    io.saveFigure(plots.trapStatistics(data,p),data,'trapping_statistics',p);
    io.saveFigure(plots.singleTrap(data,p),data,'trapping_singleTrap',p);
    io.saveFigure(plots.releaseCurves(data,p),data,'release',p);
end
