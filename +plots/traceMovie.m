function traceMovie(data,movieID,p)
%TRACEMOVIE saves an animated GIF of the moving particles of one movie
    T    = analysis.selectTraces(data.tracks(data.tracks.movie == movieID,:),p.traceMinFrames);
    file = [io.outputName(data,sprintf('traceMovie_movie%d',movieID),p) '.gif'];
    XYZ  = T{:,{'x','y','z'}}/1000;
    fig  = figure('Color','w','Visible','off','Position',[50 50 700 600]);
    ax   = axes(fig);
    for f = p.movieFrames(1):p.movieFrames(2)
        cla(ax); hold(ax,'on');
        tail = T(T.frame > f-p.movieTail & T.frame <= f,:);
        now  = T.frame == f;
        if ~isempty(tail), plots.coloredTraces(ax,tail,[0 0.45 0.74],1); end
        scatter3(ax,XYZ(now,1),XYZ(now,2),XYZ(now,3),20,[0.3 0.3 0.3],'filled');
        plots.formatAxes3D(ax,[-37.5 30]);
        axis(ax,reshape([min(XYZ); max(XYZ)],1,[]));
        title(ax,sprintf('%.2f s',(f-1)*data.info.frameTime));
        [im,map] = rgb2ind(print(fig,'-RGBImage','-r80'),256);
        if f == p.movieFrames(1)
            imwrite(im,map,file,'gif','LoopCount',Inf,'DelayTime',1/p.movieRate);
        else
            imwrite(im,map,file,'gif','WriteMode','append','DelayTime',1/p.movieRate);
        end
    end
    close(fig);
end
