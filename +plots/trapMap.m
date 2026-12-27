function fig = trapMap(data,p)
%TRAPMAP the trap array with the trapping events, the sliding particles, and
%the particles that were stuck from the start
    n = numel(data); [fig,tl] = plots.newFigure(1,n,p,[620 720]);
    for d = 1:n
        ax = nexttile(tl); hold(ax,'on'); box(ax,'on'); axis(ax,'image');
        T = data(d).tracks; S = data(d).slides; E = data(d).events; Q = data(d).info.immobileSites; A = data(d).array;
        limits = data(d).info.fieldOfView/1000; names = {}; h = gobjects(0);
        rows   = arrayfun(@(a,b) [a:b NaN],S.firstRow,S.lastRow,'UniformOutput',false); rows = [rows{:} NaN];
        line   = NaN(numel(rows),2); ok = ~isnan(rows); line(ok,:) = [T.x(rows(ok)) T.y(rows(ok))]/1000;
        h(1)   = plot(ax,line(:,1),line(:,2),'Color',[0.65 0.75 0.9]); names{1} = sprintf('sliding (%d)',height(S));
        h(2)   = plot(ax,[Q.x;NaN]/1000,[Q.y;NaN]/1000,'x','Color',[0.5 0.5 0.5]); names{2} = 'stuck from the start';
        h(3)   = plot(ax,[E.x;NaN]/1000,[E.y;NaN]/1000,'.','Color',[0.85 0.2 0.1],'MarkerSize',10); names{3} = sprintf('trapping events (%d)',height(E));
        if ~isempty(A)
            [i,j]  = meshgrid(-50:50); trap = (A.origin+[i(:) j(:)]*A.vectors')/1000;
            h(4)   = plot(ax,trap(:,1),trap(:,2),'ok','MarkerSize',9); names{4} = 'trap array';
        end
        xlim(ax,limits(:,1)); ylim(ax,limits(:,2)); xlabel(ax,'X (\mum)'); ylabel(ax,'Y (\mum)');
        title(ax,data(d).info.label,'Interpreter','none'); legend(ax,h,names,'Location','southoutside','NumColumns',2);
    end
end
