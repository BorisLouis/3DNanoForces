function fig = selectedTraces(data,traceIDs,p)
%SELECTEDTRACES chosen traces, or the longest ones when traceIDs is empty,
%in 3D and as height against time
    T = data.tracks;
    if isempty(traceIDs)
        [ids,~,k] = unique(T.trace);
        [~,order] = sort(accumarray(k,1),'descend');
        traceIDs  = ids(order(1:min(p.nExamples,numel(ids))));
    end
    n = numel(traceIDs);
    [fig,tl] = plots.newFigure(2,n,p,[360 340]);
    for i = 1:n
        one = T(T.trace == traceIDs(i),:);
        assert(~isempty(one),'Trace %d does not exist in %s',traceIDs(i),data.info.name);
        ax = nexttile(tl,i);
        plots.coloredTraces(ax,one,one.time,1.5);
        plots.formatAxes3D(ax,[-37.5 30]);
        title(ax,sprintf('trace %d, movie %d',traceIDs(i),one.movie(1)));
        ax = nexttile(tl,n+i);
        plot(ax,one.time,one.z/1000,'k'); xlabel(ax,'Time (s)'); ylabel(ax,'Z (\mum)');
        xline(ax,p.fieldOff,'--r');
    end
end
