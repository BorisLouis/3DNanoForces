function fig = bitExamples(data,traps,bits,p)
%BITEXAMPLES sequence of particles in single traps, one column per trap
%   Top    : intensity of the trap in both channels with the levels found.
%            Each step up is one more particle on top of those already there,
%            each step down is a loss
%   Middle : one bar per particle, in order of arrival. A black arrow at the
%            end means that a particle was tracked on its way out
%   Bottom : distance of the tracked particles to the trap
    n = height(traps); colors = plots.dataColors(2); time = p.fieldOn:0.01:p.fieldOff;
    [fig,tl] = plots.newFigure(3,n,p,[380 330]);
    for i = 1:n
        trap = traps(i,:); own = bits(bits.row == trap.row,:);
        ax = [nexttile(tl,i) nexttile(tl,n+i) nexttile(tl,2*n+i)]; set(ax,'NextPlot','add','Box','on');
        for c = 1:2
            S     = multicolor.trapSignal(data,trap,c,p);
            b     = own(own.color == c,:);
            plot(ax(1),S.time,S.intensity,'.','Color',[colors(c,:)*0.5+0.5],'MarkerSize',4);
            %connected levels: a step up is one more particle on top of the others
            if ~isempty(b)
                stairs(ax(1),[b.time(1); b.time; p.fieldOff],[0; b.level; b.level(end)],'-','Color',colors(c,:),'LineWidth',2.5);
            end
            T = data(c).tracks(data(c).tracks.movie == trap.movie,:);
            d = hypot(T.x-trap.x,T.y-trap.y); near = d <= p.trapRadius & abs(T.z) <= p.trapHeight;
            for id = unique(T.trace(near))'
                t = T.trace == id; plot(ax(3),T.time(t),d(t)/1000,'Color',colors(c,:));
            end
        end
        %the bits: one row per particle, in order of arrival
        in = own(own.change > 0,:);
        for k = 1:height(in)
            loss = own(own.color == in.color(k) & own.time > in.time(k) & own.number < in.number(k),:);
            [stop,j] = min([loss.time; p.fieldOff]);
            rectangle(ax(2),'Position',[in.time(k) k-0.4 max(stop-in.time(k),0.02) 0.8],'FaceColor',colors(in.color(k),:),'EdgeColor','none');
            if j <= height(loss) && loss.seen(j)           %tracked on its way out
                plot(ax(2),stop,k,'>','Color','k','MarkerFaceColor','k','MarkerSize',6);
            end
            text(ax(2),in.time(k),k,sprintf('%d ',in.color(k)),'HorizontalAlignment','right','FontWeight','bold','Color',colors(in.color(k),:));
        end
        set(ax(2),'YTick',1:height(in),'YLim',[0.4 max(height(in),2)+0.6]);
        ylim(ax(3),[0 p.bitRange/1000]); yline(ax(3),p.trapRadius/1000,':k');
        set(ax,'XLim',[p.fieldOn-1 p.fieldOff+1]);
        plots.fieldLines(ax,p);
        title(ax(1),sprintf('stored: %s   (movie %d, %.1f, %.1f \\mum)',trap.sequence,trap.movie,trap.x/1000,trap.y/1000));
        xlabel(ax(3),'Time since field on (s)');
        if i == 1
            ylabel(ax(1),'Intensity in the trap'); ylabel(ax(2),'Particle (order of arrival)'); ylabel(ax(3),'Distance to the trap (\mum)');
        end
    end
    names = plots.labels(data);
    title(tl,{'Particles arriving in one trap',sprintf('1 = %s, magenta',names{1}),sprintf('2 = %s, green',names{2})},'Interpreter','none');
end
