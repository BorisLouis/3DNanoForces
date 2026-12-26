function fig = vectorField(data,p)
%VECTORFIELD the largest vectors in 3D, color and length show the magnitude
    [fig,tl] = plots.newFigure(1,numel(data),p,[700 600]);
    for d = 1:numel(data)
        V = sortrows(data(d).vectors,'magnitude','descend');
        V = V(1:min(p.maxArrows,height(V)),:);
        s = p.arrowLength/1000/max(V.magnitude);
        ax = nexttile(tl); colormap(ax,'jet'); set(fig,'CurrentAxes',ax);
        plots.quiverC3D(V.x/1000,V.y/1000,V.z/1000,V.u*s,V.v*s,V.w*s,'LineWidth',0.8);
        plots.formatAxes3D(ax,[-37.5 30]); clim(ax,[0 max(V.magnitude)]);
        cb = colorbar(ax); cb.Label.String = plots.quantityLabel(p);
        title(ax,sprintf('%s, %d largest vectors',data(d).info.label,height(V)),'Interpreter','none');
    end
end
