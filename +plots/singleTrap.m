function fig = singleTrap(data,p)
%SINGLETRAP all trapping events on top of each other, as if there was only
%one trap. Color is the time before trapping.
    [fig,tl] = plots.newFigure(numel(data),3,p);
    views = {[-37.5 30],[0 90]};
    for d = 1:numel(data)
        E = data(d).events(data(d).events.arrival,:);
        C = analysis.centerOnTrap(data(d).tracks,E);
        if isempty(C), continue, end
        C.trace = C.event;                                 %one line per event
        for v = 1:2
            ax = nexttile(tl,(d-1)*3+v); hold(ax,'on');
            plots.coloredTraces(ax,C,min(C.sinceTrapped,0),p.lineWidth);
            plots.formatAxes3D(ax,views{v}); clim(ax,[-p.approachTime 0]);
            xlim(ax,[-1 1]*p.singleTrapRange/1000); ylim(ax,[-1 1]*p.singleTrapRange/1000);
            title(ax,sprintf('%s, %d events',data(d).info.label,height(E)),'Interpreter','none');
        end
        cb = colorbar(ax); cb.Label.String = 'Time before trapping (s)';
        ax = nexttile(tl,d*3); hold(ax,'on');
        edges = -p.approachTime:p.approachBin:p.approachTime;
        k     = discretize(C.sinceTrapped,edges);
        t     = edges(1:end-1)+p.approachBin/2;
        h(1)  = plotBand(ax,t,hypot(C.x,C.y)/1000,k,[0 0.45 0.74]);
        h(2)  = plotBand(ax,t,abs(C.z)/1000,k,[0.85 0.33 0.1]);
        xline(ax,0,'--k'); box(ax,'on'); xlabel(ax,'Time since trapping (s)'); ylabel(ax,'Median distance (\mum)');
        legend(ax,h,{'to the trap in XY','to the interface'},'Location','northeast');
    end
end

function h = plotBand(ax,t,v,k,color)
    %median with the range from the 25th to the 75th percentile
    q = NaN(3,numel(t));
    for i = unique(k(~isnan(k)))'
        q(:,i) = prctile(v(k == i),[25 50 75]);
    end
    ok = ~isnan(q(2,:));
    fill(ax,[t(ok) fliplr(t(ok))],[q(1,ok) fliplr(q(3,ok))],color,'FaceAlpha',0.2,'EdgeColor','none');
    h = plot(ax,t,q(2,:),'Color',color,'LineWidth',2);
end
