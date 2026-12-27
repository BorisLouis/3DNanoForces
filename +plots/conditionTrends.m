function fig = conditionTrends(sets,results,series,p)
%CONDITIONTRENDS result against voltage or frequency for all series
%   Dots: single movies. Line: mean of the movies.
    variables = unique({series.variable},'stable');
    [fig,tl]  = plots.newFigure(numel(variables),4,p,[460 420]);
    values    = {@(R) R.rate,@(R) R.rate/mean(R.bulk),@(R) R.dwell,@(R) R.stuck};
    labels    = {'Trapping events per second','Events per second / concentration (1000 \mum^3)',...
        'Median time in trap (s)','Fraction still in the trap after field off'};
    for v = 1:numel(variables)
        own = series(strcmp({series.variable},variables{v})); colors = lines(numel(own));
        for k = 1:4
            ax = nexttile(tl); hold(ax,'on'); box(ax,'on'); h = gobjects(1,numel(own));
            for i = 1:numel(own)
                x = sets.(variables{v})(own(i).rows); y = arrayfun(@(R) values{k}(R),results(own(i).rows),'UniformOutput',false);
                for j = 1:numel(x), plot(ax,repmat(x(j),size(y{j})),y{j},'.','Color',colors(i,:)*0.5+0.5,'MarkerSize',9); end
                h(i) = plot(ax,x,cellfun(@(q) mean(q,'omitnan'),y),'-o','Color',colors(i,:),'MarkerFaceColor',colors(i,:),'LineWidth',1.8);
            end
            if strcmp(variables{v},'frequency'), set(ax,'XScale','log'); xlabel(ax,'Frequency (Hz)'); else, xlabel(ax,'Voltage (V)'); end
            ylabel(ax,labels{k}); if k == 1, legend(ax,h,{own.name},'Location','best'); end
        end
    end
end
