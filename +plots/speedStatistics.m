function fig = speedStatistics(data,p)
%SPEEDSTATISTICS distribution of the magnitude as violins, and the mean
%vertical component against height
    n = numel(data); colors = plots.dataColors(n); label = plots.quantityLabel(p);
    [fig,tl] = plots.newFigure(1,2,p); ax = nexttile(tl);
    all    = cat(1,data.vectors);
    edges  = linspace(0,prctile(all.magnitude,99),p.violinBins+1); centers = edges(1:end-1)+diff(edges)/2;
    counts = arrayfun(@(x) [centers' histcounts(x.vectors.magnitude,edges)'],data,'UniformOutput',false);
    set(fig,'CurrentAxes',ax);
    plots.distributionPlot(ax,counts,'showMM',0,'globalNorm',3,'color',num2cell(colors,2)');
    hold(ax,'on'); plot(ax,1:n,arrayfun(@(x) median(x.vectors.magnitude),data),'wo','MarkerFaceColor','k');
    set(ax,'XTick',1:n,'XTickLabel',plots.labels(data),'TickLabelInterpreter','none');
    ylabel(ax,label); title(ax,'Distribution (dot: median)');

    ax = nexttile(tl); hold(ax,'on');
    edges = p.zRange(1):p.fieldBinZ:p.zRange(2); h = gobjects(1,n); sz = [numel(edges)-1 1];
    for d = 1:n
        V = data(d).vectors; k = discretize(V.z,edges); ok = ~isnan(k);
        N = accumarray(k(ok),1,sz);
        m = accumarray(k(ok),V.w(ok),sz)./N;
        s = accumarray(k(ok),V.w(ok),sz,@std)./sqrt(N);
        m(N < p.fieldMinCount) = NaN;
        h(d) = errorbar(ax,(edges(1:end-1)+p.fieldBinZ/2)/1000,m,s,'-o','Color',colors(d,:),'MarkerSize',3);
    end
    yline(ax,0,':k'); box(ax,'on'); xlabel(ax,'Z (\mum), interface at 0'); ylabel(ax,['Mean vertical component, ' label]);
    title(ax,'Along Z'); legend(ax,h,plots.labels(data),'Interpreter','none');
end
