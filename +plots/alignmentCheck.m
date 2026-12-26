function fig = alignmentCheck(data,p)
%ALIGNMENTCHECK immobile particles and height distribution of each movie
%after alignment. Aligned movies overlap.
    [fig,tl] = plots.newFigure(numel(data),2,p);
    for d = 1:numel(data)
        movies = data(d).info.movies; colors = lines(numel(movies)); S = data(d).info.immobileSites;
        a = nexttile(tl); hold(a,'on'); b = nexttile(tl); hold(b,'on');
        T = [data(d).tracks; data(d).immobile];
        for m = 1:numel(movies)
            in = S.movie == movies(m);
            plot(a,S.x(in)/1000,S.y(in)/1000,'o','Color',colors(m,:),'MarkerSize',4+3*m);
            histogram(b,T.z(T.movie == movies(m))/1000,'BinWidth',p.interfaceBin/1000,'DisplayStyle','stairs','EdgeColor',colors(m,:));
        end
        axis(a,'image'); box(a,'on'); xlabel(a,'X (\mum)'); ylabel(a,'Y (\mum)');
        title(a,[data(d).info.label ', immobile particles'],'Interpreter','none');
        legend(a,compose('movie %d',movies),'Location','eastoutside');
        xline(b,0,'--k'); box(b,'on'); xlabel(b,'Z (\mum), interface at 0'); ylabel(b,'Localizations'); title(b,'Height');
    end
end
