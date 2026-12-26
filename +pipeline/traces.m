function traces(data,p)
%TRACES makes and saves all trace figures of one or more datasets
    io.saveFigure(plots.traces3D(data,p),data,'traces3D',p);
    for d = 1:numel(data)
        io.saveFigure(plots.selectedTraces(data(d),p.selectedTraces,p),data(d),'selectedTraces',p);
        if p.makeMovie
            arrayfun(@(m) plots.traceMovie(data(d),m,p),data(d).info.movies);
        end
    end
end
