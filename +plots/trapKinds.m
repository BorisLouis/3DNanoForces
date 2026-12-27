function fig = trapKinds(data,traps,chance,p)
%TRAPKINDS number and position of the traps with one or both colors
    kinds  = ["only color 1","only color 2","both together","both in turn"];
    colors = [plots.dataColors(2); 0 0 0; 0.95 0.6 0.1];
    [fig,tl] = plots.newFigure(1,2,p);
    ax = nexttile(tl); hold(ax,'on');
    for k = 1:4, bar(ax,k,sum(traps.kind == kinds(k)),'FaceColor',colors(k,:)); end
    h = plot(ax,[2.6 3.4; 3.6 4.4]',[chance; chance],'--r','LineWidth',2);
    set(ax,'XTick',1:4,'XTickLabel',["only "+string(plots.labels(data)) kinds(3:4)],'Box','on','TickLabelInterpreter','none');
    ylabel(ax,'Traps (all movies)'); legend(ax,h(1),'expected by chance','Location','northeast');
    ax = nexttile(tl); hold(ax,'on');
    for k = 1:4
        in = traps.kind == kinds(k); scatter(ax,traps.x(in)/1000,traps.y(in)/1000,14+10*(k > 2),colors(k,:),'filled');
    end
    axis(ax,'image'); box(ax,'on'); xlabel(ax,'X (\mum)'); ylabel(ax,'Y (\mum)'); title(ax,'Position of the traps');
end
