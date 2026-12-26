function fig = trapStatistics(data,p)
%TRAPSTATISTICS time spent in the trap, height in the trap, events per trap,
%and a map of the events
    n = numel(data); colors = plots.dataColors(n);
    [fig,tl] = plots.newFigure(1,3+n,p,[380 420]);
    ax = [nexttile(tl) nexttile(tl) nexttile(tl)]; set(ax,'NextPlot','add');
    for d = 1:n
        E = data(d).events; s = {'DisplayStyle','stairs','EdgeColor',colors(d,:),'LineWidth',1.5};
        histogram(ax(1),E.tEnd-E.tStart,'BinWidth',p.dwellBin,s{:});
        histogram(ax(2),E.z/1000,'BinWidth',p.interfaceBin/1000,s{:});
        histogram(ax(3),data(d).traps.events,'BinMethod','integers',s{:});
        m = nexttile(tl); scatter(m,E.x/1000,E.y/1000,12,E.tStart,'filled'); axis(m,'image'); box(m,'on');
        clim(m,[p.fieldOn p.fieldOff]); cb = colorbar(m); cb.Label.String = 'Trapping time (s)';
        xlabel(m,'X (\mum)'); ylabel(m,'Y (\mum)'); title(m,data(d).info.label,'Interpreter','none');
    end
    set(ax([1 3]),'YScale','log'); set(ax,'Box','on');
    xlabel(ax(1),'Observed time in trap (s)'); ylabel(ax(1),'Events');
    xlabel(ax(2),'Height in trap (\mum)');     ylabel(ax(2),'Events');
    xlabel(ax(3),'Events per trap');           ylabel(ax(3),'Traps');
    legend(ax(1),plots.labels(data),'Interpreter','none');
end
