function fig = surface3D(data,p)
%SURFACE3D volume where the particles are, as a smoothed surface colored by z
    limits = plots.commonLimits(data,p);
    center = @(e) (e(1:end-1)+diff(e)/2)/1000;
    [fig,tl] = plots.newFigure(1,numel(data),p);
    for d = 1:numel(data)
        H     = analysis.density3D(data(d).tracks,p.surfaceBin(1),p.surfaceBin(2),limits);
        S     = smooth3(H.counts,'gaussian',5);
        level = prctile(S(S > 0),p.surfacePercentile);
        iso   = isosurface(center(H.x),center(H.y),center(H.z),S,level);
        ax    = nexttile(tl);
        patch(ax,iso,'FaceVertexCData',iso.vertices(:,3),'FaceColor','interp','EdgeColor','none');
        plots.formatAxes3D(ax,[-37.5 30]); camlight(ax); lighting(ax,'gouraud'); colormap(ax,'parula');
        title(ax,sprintf('%s, densest %g%%',data(d).info.label,100-p.surfacePercentile),'Interpreter','none');
    end
end
