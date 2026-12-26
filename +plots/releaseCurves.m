function fig = releaseCurves(data,p)
%RELEASECURVES what happens after the field is switched off: particles near
%the interface, time until trapped particles leave, and their height
    n = numel(data); colors = plots.dataColors(n);
    [fig,tl] = plots.newFigure(1,3,p);
    ax = [nexttile(tl) nexttile(tl) nexttile(tl)]; set(ax,'NextPlot','add'); h = gobjects(1,n);
    for d = 1:n
        T = data(d).tracks; R = analysis.release(T,data(d).events,data(d).info,p);
        plot(ax(1),R.t,R.near,'Color',[colors(d,:) 0.3]);
        h(d) = plot(ax(1),R.t,mean(R.near,1),'Color',colors(d,:),'LineWidth',2);
        if any(R.left)
            [f,x] = ecdf(R.delay,'Censoring',~R.left,'Function','survivor'); %corrects for ended traces
            stairs(ax(2),x,f,'Color',colors(d,:),'LineWidth',2,...
                'DisplayName',sprintf('%s: %d particles, %d seen leaving',data(d).info.label,numel(R.delay),sum(R.left)));
        end
        for i = 1:numel(R.rows)
            r = R.rows{i}; plot(ax(3),T.time(r)-p.fieldOff,T.z(r)/1000,'Color',[colors(d,:) 0.4]);
        end
    end
    set(ax,'Box','on'); xline(ax(1),0,'--k','field off'); ylim(ax(2),[0 1]);
    ylabel(ax(1),'Particles near the interface (relative)'); ylabel(ax(2),'Fraction still trapped'); ylabel(ax(3),'Z (\mum)');
    arrayfun(@(a) xlabel(a,'Time after field off (s)'),ax);
    legend(ax(1),h,plots.labels(data),'Interpreter','none','Location','southwest');
    legend(ax(2),'show','Interpreter','none','Location','northoutside');
end
