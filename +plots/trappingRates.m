function fig = trappingRates(data,p)
%TRAPPINGRATES trapping events of all traps together: events per second and
%cumulative events, as mean per movie with the single movies as thin lines
    colors = plots.dataColors(numel(data));
    [fig,tl] = plots.newFigure(1,2,p);
    a = nexttile(tl); hold(a,'on'); b = nexttile(tl); hold(b,'on'); h = gobjects(1,numel(data));
    for d = 1:numel(data)
        E = data(d).events;
        if p.arrivalsOnly, E = E(E.arrival,:); end
        R = analysis.trappingRate(E,data(d).info.movies,p);
        plot(a,R.t,R.rate,'Color',[colors(d,:) 0.3]);
        plot(a,R.t,mean(R.rate,1),'-o','Color',colors(d,:),'MarkerFaceColor',colors(d,:),'LineWidth',1.5);
        plot(b,R.edges,[zeros(size(R.rate,1),1) R.cumulative],'Color',[colors(d,:) 0.3]);
        h(d) = plot(b,R.edges,[0 mean(R.cumulative,1)],'Color',colors(d,:),'LineWidth',2);
    end
    xlabel(a,'Time (s)'); ylabel(a,'Trapping events per second and movie'); box(a,'on');
    xlabel(b,'Time (s)'); ylabel(b,'Cumulative trapping events per movie'); box(b,'on');
    legend(b,h,plots.labels(data),'Location','northwest','Interpreter','none');
end
