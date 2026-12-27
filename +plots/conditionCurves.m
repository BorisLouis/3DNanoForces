function fig = conditionCurves(sets,results,series,p)
%CONDITIONCURVES trapping against time for all conditions of one series
%   Line: mean of the movies. Band: standard error of the mean.
%   Second panel: divided by the mean concentration, because more
%   particles in the sample also give more events.
    [fig,tl] = plots.newFigure(2,3,p,[560 460]);
    ax = arrayfun(@(k) nexttile(tl),1:6); set(ax,'NextPlot','add','Box','on');
    n  = numel(series.rows); colors = parula(n+1); h = gobjects(1,n); names = cell(1,n);
    for i = 1:n
        k = series.rows(i); R = results(k);
        h(i) = band(ax(1),R.t,R.events,colors(i,:));
        band(ax(2),R.t,R.events/mean(R.bulk),colors(i,:));
        band(ax(3),R.t,R.filled,colors(i,:));
        band(ax(4),R.t,R.trapped,colors(i,:));
        band(ax(5),R.t,R.sliding,colors(i,:));
        band(ax(6),R.t,R.near,colors(i,:));
        if strcmp(series.variable,'voltage'), name = sprintf('%g V',sets.voltage(k)); else, name = plots.frequencyLabel(sets.frequency(k)); end
        names{i} = sprintf('%s (%d movies)',name,size(R.events,1));
    end
    labels = {'Cumulative trapping events per movie','Cumulative events / concentration (1000 \mum^3)',...
        'Traps that caught a particle, per movie','Particles in traps at the same time',...
        'Particles sliding along a line at the same time','Particles near the interface'};
    for k = 1:6, xlabel(ax(k),'Time since field on (s)'); ylabel(ax(k),labels{k}); xlim(ax(k),[p.fieldOn p.fieldOff]); ylim(ax(k),[0 inf]); end
    legend(ax(1),h,names,'Location','northwest');
    title(tl,sprintf('%s: effect of the %s',series.name,series.variable));
end

function h = band(ax,t,v,color)
    m = mean(v,1); s = std(v,0,1)/sqrt(size(v,1));
    if size(v,1) > 1, fill(ax,[t fliplr(t)],[m-s fliplr(m+s)],color,'FaceAlpha',0.2,'EdgeColor','none'); end
    h = plot(ax,t,m,'Color',color,'LineWidth',2);
end
