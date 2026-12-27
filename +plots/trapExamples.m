function fig = trapExamples(data,examples,p)
%TRAPEXAMPLES one column per example trap: traces of both colors in 3D,
%distance to the trap in time and height in time
    n = height(examples); colors = plots.dataColors(2);
    [fig,tl] = plots.newFigure(3,n,p,[330 330]);
    for i = 1:n
        ex = examples(i,:);
        ax = [nexttile(tl,i) nexttile(tl,n+i) nexttile(tl,2*n+i)]; set(ax,'NextPlot','add');
        for c = 1:2
            T    = data(c).tracks(data(c).tracks.movie == ex.movie,:);
            in   = hypot(T.x-ex.x,T.y-ex.y) <= p.trapRadius & abs(T.z) <= p.trapHeight & T.time >= p.fieldOn & T.time <= p.fieldOff;
            T    = T(ismember(T.trace,unique(T.trace(in))),:);
            if isempty(T), continue, end
            plots.coloredTraces(ax(1),T,colors(c,:),1);
            for id = unique(T.trace)'
                t = T.trace == id;
                plot(ax(2),T.time(t),hypot(T.x(t)-ex.x,T.y(t)-ex.y)/1000,'Color',colors(c,:));
                plot(ax(3),T.time(t),T.z(t)/1000,'Color',colors(c,:));
            end
        end
        plots.formatAxes3D(ax(1),[-37.5 30]); set(ax,'Box','on');
        title(ax(1),sprintf('movie %d, (%.1f, %.1f) \\mum',ex.movie,ex.x/1000,ex.y/1000));
        yline(ax(2),p.trapRadius/1000,':k'); yline(ax(3),[-1 1]*p.trapHeight/1000,':k');
        xline(ax(2),p.fieldOff,'--r'); xline(ax(3),p.fieldOff,'--r');
        ylabel(ax(2),'Distance to trap (\mum)'); ylabel(ax(3),'Z (\mum)'); xlabel(ax(3),'Time since field on (s)');
    end
    title(tl,sprintf('%s (%s magenta, %s green)',examples.kind(1),data(1).info.label,data(2).info.label),'Interpreter','none');
end
