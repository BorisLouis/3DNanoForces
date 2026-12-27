function fig = bitSummary(data,traps,bits,p)
%BITSUMMARY all traps with their arrivals, the sequences found, which color
%follows which, and the number of particles that are stored in time
    colors = plots.dataColors(2); names = plots.labels(data);
    [fig,tl] = plots.newFigure(2,2,p,[620 460]);

    ax = nexttile(tl); hold(ax,'on'); box(ax,'on');
    more  = find(traps.nBits >= 2);
    first = arrayfun(@(i) min(bits.time(bits.row == i)),more);
    [~,o] = sort(first,'descend'); more = more(o);
    for k = 1:numel(more)
        for c = 1:2
            b = bits(bits.row == more(k) & bits.color == c,:); edges = [b.time; p.fieldOff];
            for j = find(b.number > 0)'
                plot(ax,edges(j:j+1),k+[1 1]*0.2*(1.5-c)*2,'-','Color',[colors(c,:) 0.6],'LineWidth',1+1.5*b.number(j));
            end
            in = b.change > 0; plot(ax,b.time(in),k+0.2*(1.5-c)*2*ones(sum(in),1),'o','MarkerSize',5,'MarkerFaceColor',colors(c,:),'MarkerEdgeColor','k');
        end
    end
    set(ax,'YTick',1:numel(more),'YTickLabel',traps.sequence(more),'YLim',[0 numel(more)+1],'XLim',[p.fieldOn p.fieldOff],'FontSize',8);
    plots.fieldLines(ax,p); xlabel(ax,'Time since field on (s)'); title(ax,'Traps with more than one particle (dot = arrival)');

    ax = nexttile(tl);
    [sequence,~,k] = unique(traps.sequence); n = accumarray(k,1);
    [n,o] = sort(n); sequence = sequence(o);
    barh(ax,n,'FaceColor',[0.4 0.4 0.4]); set(ax,'YTick',1:numel(n),'YTickLabel',sequence,'FontSize',8);
    xlabel(ax,'Traps'); title(ax,sprintf('Sequences (%d traps, %d movies)',height(traps),numel(data(1).info.movies)));

    ax = nexttile(tl); follow = zeros(2);
    for i = 1:height(traps)
        c = bits.color(bits.row == i & bits.change > 0);
        follow = follow+histcounts2(c(1:end-1),c(2:end),0.5:2.5,0.5:2.5);
    end
    imagesc(ax,follow); colormap(ax,flipud(gray)*0.6+0.4); axis(ax,'image');
    for i = 1:2, for j = 1:2, text(ax,j,i,sprintf('%d',follow(i,j)),'HorizontalAlignment','center','FontSize',16); end, end
    set(ax,'XTick',1:2,'XTickLabel',names,'YTick',1:2,'YTickLabel',names,'TickLabelInterpreter','none');
    xlabel(ax,'Next particle'); ylabel(ax,'Particle already there'); title(ax,'Which color lands on which');

    ax = nexttile(tl); hold(ax,'on'); box(ax,'on'); time = p.fieldOn:0.05:p.fieldOff;
    for c = 1:2
        n = zeros(size(time));
        for i = 1:height(traps), n = n+multicolor.countInTrap(bits(bits.row == i & bits.color == c,:),time); end
        plot(ax,time,n/numel(data(1).info.movies),'Color',colors(c,:),'LineWidth',2);
    end
    plots.fieldLines(ax,p); xlabel(ax,'Time since field on (s)'); ylabel(ax,'Particles in traps per movie');
    legend(ax,names,'Location','northwest','Interpreter','none'); title(ax,'Stored particles');
end
