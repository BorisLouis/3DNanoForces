function fig = heatmapZT(data,p,as3D)
%HEATMAPZT concentration against height and time, flat or as a 3D surface
    [first,last] = analysis.commonTime(data);
    C   = arrayfun(@(d) analysis.concentrationZT(d.tracks,d.info,p.heatmapBinT,p.heatmapBinZ,p.zRange,[first last]),data);
    top = max(arrayfun(@(c) prctile(c.map(:),p.heatmapPercentile),C));
    [fig,tl] = plots.newFigure(1,numel(data),p);
    for d = 1:numel(data)
        ax = nexttile(tl);
        t = C(d).t(1:end-1)+p.heatmapBinT/2; z = (C(d).z(1:end-1)+p.heatmapBinZ/2)/1000;
        if as3D
            surf(ax,t,z,C(d).map,'EdgeColor','none'); view(ax,[-40 40]); zlabel(ax,'Particles per 1000 \mum^3');
        else
            imagesc(ax,t,z,C(d).map); axis(ax,'xy','tight'); xline(ax,p.fieldOn,'--w','field on'); xline(ax,p.fieldOff,'--w','field off');
        end
        clim(ax,[0 top]); colormap(ax,'turbo');
        cb = colorbar(ax); cb.Label.String = 'Particles per 1000 \mum^3';
        xlabel(ax,'Time since field on (s)'); ylabel(ax,'Z (\mum), interface at 0'); title(ax,data(d).info.label,'Interpreter','none');
    end
end
