function fig = traces3D(data,p)
%TRACES3D time-colored traces in 3D and from the top and the side, one row
%per dataset
    views = {[-37.5 30],[0 90],[0 0]}; names = {'3D','top','side'};
    [fig,tl] = plots.newFigure(numel(data),3,p);
    for d = 1:numel(data)
        T = analysis.selectTraces(data(d).tracks,p.traceMinFrames);
        T = T(ismember(T.trace,randomPart(unique(T.trace),p.traceFraction)),:);
        [c,label] = plots.traceTime(T,p.timeColor);
        for v = 1:3
            ax = nexttile(tl); hold(ax,'on');
            plots.coloredTraces(ax,T,c,p.lineWidth);
            plots.formatAxes3D(ax,views{v});
            if ~isempty(p.traceLimits), axis(ax,p.traceLimits); end
            title(ax,sprintf('%s, %s (%d traces)',data(d).info.label,names{v},numel(unique(T.trace))),'Interpreter','none');
        end
        cb = colorbar(ax); cb.Label.String = label;
    end
end

function ids = randomPart(ids,fraction)
    ids = ids(rand(RandStream('twister','Seed',1),size(ids)) <= fraction); %same traces every time
end
