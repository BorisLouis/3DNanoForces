function fig = overlayTraces(data,p)
%OVERLAYTRACES traces of all datasets in the same plot, one color each
    views = {[-37.5 30],[0 90],[0 0]}; colors = plots.dataColors(numel(data));
    [fig,tl] = plots.newFigure(1,3,p); h = gobjects(1,numel(data));
    for v = 1:3
        ax = nexttile(tl); hold(ax,'on');
        for d = 1:numel(data)
            T = analysis.selectTraces(data(d).tracks,p.traceMinFrames);
            plots.coloredTraces(ax,T,colors(d,:),p.lineWidth);
            h(d) = plot3(ax,NaN,NaN,NaN,'Color',colors(d,:),'LineWidth',2);
        end
        plots.formatAxes3D(ax,views{v});
        if ~isempty(p.traceLimits), axis(ax,p.traceLimits); end
    end
    legend(ax,h,plots.labels(data),'Interpreter','none');
end
