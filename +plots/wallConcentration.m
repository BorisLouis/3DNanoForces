function fig = wallConcentration(data,traps,bits,p)
%WALLCONCENTRATION which color is captured at the interface and which is not
%   Row 1 : particles near the interface in time, in a trap or moving
%   Row 2 : concentration against height, for every phase of the field
%   Row 3 : distance covered along X and Y by the particles that are not in
%           a trap, near the interface
    colors = plots.dataColors(2); gray = [0.65 0.65 0.65]; nPhase = numel(p.phases)-1; styles = {'-','--',':','-.'};
    [fig,tl] = plots.newFigure(3,2,p,[560 340]);
    [first,last] = analysis.commonTime(data);
    edges = first:p.wallBinT:last; t = edges(1:end-1)+p.wallBinT/2;
    zEdges = p.zRange(1):p.heatmapBinZ:p.zRange(2); top = zeros(3,2); ax = gobjects(3,2);
    for c = 1:2
        T = data(c).tracks; info = data(c).info; nMovies = numel(info.movies);
        state = multicolor.wallState(T,traps,bits,c,p);
        ax(1,c) = nexttile(tl,c); hold(ax(1,c),'on');
        n = @(s) histcounts(T.time(state == s),edges)*info.frameTime/p.wallBinT/nMovies;
        h = area(ax(1,c),t,[n(2);n(1)]','EdgeColor','none'); h(1).FaceColor = colors(c,:); h(2).FaceColor = gray;
        top(1,c) = max(n(2)+n(1));
        plots.fieldLines(ax(1,c),p);
        xlabel(ax(1,c),'Time since field on (s)'); ylabel(ax(1,c),'Particles near the interface');
        legend(ax(1,c),{'in a trap','moving'},'Location','northwest'); title(ax(1,c),info.label,'Interpreter','none');

        ax(2,c) = nexttile(tl,2+c); hold(ax(2,c),'on'); lines = gobjects(0); names = {};
        volume = prod(diff(info.fieldOfView))*p.heatmapBinZ*1e-9/1000*nMovies;
        for k = 1:nPhase
            on     = T.time >= p.phases(k) & T.time < p.phases(k+1); frames = diff(p.phases(k:k+1))/info.frameTime;
            for s = 1:2                                    %all particles, and those in a trap
                C = histcounts(T.z(on & state >= 2*(s-1)),zEdges)/volume/frames;
                shade = {gray*0.6,colors(c,:)};
                lines(end+1) = stairs(ax(2,c),zEdges(1:end-1)/1000,C,styles{k},'Color',shade{s},'LineWidth',1.6); %#ok<AGROW>
                what = {'all','in a trap'}; names{end+1} = sprintf('%g-%g s, %s',p.phases(k:k+1),what{s}); %#ok<AGROW>
                top(2,c) = max([top(2,c) C]);
            end
        end
        xline(ax(2,c),0,':k'); legend(ax(2,c),lines,names,'Location','north');
        xlabel(ax(2,c),'Z (\mum), interface at 0'); ylabel(ax(2,c),'Particles per 1000 \mum^3');

        ax(3,c) = nexttile(tl,4+c); hold(ax(3,c),'on'); lag = 1:p.wallLag; h = gobjects(0); names = {};
        for k = 1:nPhase
            on = state == 1 & T.time >= p.phases(k) & T.time < p.phases(k+1);
            for a = 1:2
                axisName = 'xy'; v = T.(axisName(a)); msd = NaN(size(lag));
                for g = lag
                    r = find(on(1:end-g) & on(1+g:end) & T.trace(1:end-g) == T.trace(1+g:end) & T.frame(1+g:end)-T.frame(1:end-g) == g);
                    msd(g) = mean((v(r+g)-v(r)).^2);
                end
                shade = {colors(c,:),gray*0.6};
                h(end+1) = plot(ax(3,c),lag*info.frameTime,sqrt(msd)/1000,styles{k},'Color',shade{a},'LineWidth',1.8); %#ok<AGROW>
                names{end+1} = sprintf('%g-%g s, along %s',p.phases(k:k+1),upper(axisName(a))); %#ok<AGROW>
                top(3,c) = max([top(3,c) sqrt(msd)/1000]);
            end
        end
        legend(ax(3,c),h,names,'Location','northwest'); xlabel(ax(3,c),'Time interval (s)');
        ylabel(ax(3,c),'Distance covered (\mum, RMS)'); title(ax(3,c),'Particles near the interface that are not in a trap','FontWeight','normal');
    end
    set(ax,'Box','on');
    for r = 1:3, set(ax(r,:),'YLim',[0 1.1*max(top(r,:))]); end
end
