function data = trapping(data,p)
%TRAPPING finds the trapping events and saves their tables and figures.
%   Adds data.array, data.events, data.traps and data.slides, the particles
%   that slide along a line and are not in a trap at any time. Two colors
%   have the same traps, so one array is found from both. The printed
%   summary has two controls: the events that the same search finds
%   p.trapControl nm below the interface, and at the points halfway between
%   two traps along X.
    masks = arrayfun(@(D) analysis.trapMask(D.tracks,p),data);
    find  = @(d,array) analysis.dropStuck(analysis.findTrapEvents(data(d).tracks,masks(d),p,array),data(d),p);
    stops = arrayfun(@(d) find(d,[]),1:numel(data),'UniformOutput',false); A = [];
    if p.trapArray
        A = analysis.findTrapArray(vertcat(stops{:}),p);
        if isempty(A), warning('%s: too few events to find the trap array, so all events count',data(1).info.label); end
    end
    for d = 1:numel(data)
        T = data(d).tracks; E = stops{d}; nBetween = NaN;
        S = analysis.findSliding(T,p);
        if ~isempty(A)
            E        = analysis.dropPassing(find(d,A),S,p);
            between  = A; between.origin = A.origin+A.vectors(:,1)'/2;
            nBetween = height(analysis.dropPassing(find(d,between),S,p));
        end
        below   = T; below.z = T.z+p.trapControl;
        nBelow  = height(analysis.findTrapEvents(below,masks(d),p,A));
        S       = S(~ismember(S.trace,E.trace),:);
        [E,data(d).traps] = analysis.groupTraps(E,p,A);
        data(d).array = A; data(d).events = E; data(d).slides = S;
        writetable(removevars(E,{'firstRow','lastRow'}),[io.outputName(data(d),'trapping_events',p) '.csv']);
        writetable(removevars(S,{'firstRow','lastRow'}),[io.outputName(data(d),'sliding_particles',p) '.csv']);
        fprintf('%s: %d trapping events (%d seen arriving) in %d traps, %.2f events/s per movie. Control: %d below, %d between the traps. %d stops anywhere, %d sliding particles\n',...
            data(d).info.label,height(E),sum(E.arrival),height(data(d).traps),...
            height(E)/(p.fieldOff-p.fieldOn)/numel(data(d).info.movies),nBelow,nBetween,height(stops{d}),height(S));
    end
    io.saveFigure(plots.trappingRates(data,p),data,'trapping_rate_cumulative',p);
    io.saveFigure(plots.trapStatistics(data,p),data,'trapping_statistics',p);
    io.saveFigure(plots.trapMap(data,p),data,'trapping_map',p);
    io.saveFigure(plots.singleTrap(data,p),data,'trapping_singleTrap',p);
    io.saveFigure(plots.releaseCurves(data,p),data,'release',p);
end
