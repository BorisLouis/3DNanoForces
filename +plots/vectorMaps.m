function fig = vectorMaps(data,planes,p)
%VECTORMAPS mean vectors on a grid with streamlines. One row per dataset,
%one column per plane, see analysis.binVectors.
%   data.vectors is used, and data.approach for the plane 'rz'
    names     = struct('xy','XY','xz','XZ','yz','YZ','rz','around the trap');
    axisNames = struct('x','X (\mum)','y','Y (\mum)','z','Z (\mum)','r','Distance to trap (\mum)');
    [fig,tl]  = plots.newFigure(numel(data),numel(planes),p);
    for d = 1:numel(data)
        for k = 1:numel(planes)
            ax = nexttile(tl); hold(ax,'on'); plane = planes{k};
            title(ax,sprintf('%s, %s',data(d).info.label,names.(plane)),'Interpreter','none');
            if strcmp(plane,'rz')
                V = data(d).approach; V = V(hypot(V.x,V.y) <= p.singleTrapRange,:); bin = p.trapFieldBin;
            else
                V = data(d).vectors; bin = [p.fieldBinXY p.fieldBinXY];
                if plane(2) == 'z', bin(2) = p.fieldBinZ; end
            end
            if isempty(V), continue, end
            B = analysis.binVectors(V,plane,bin,p.fieldMinCount);
            a = B.a/1000; b = B.b/1000; size2D = hypot(B.u,B.v);
            imagesc(ax,a,b,size2D,'AlphaData',~isnan(size2D)); colormap(ax,'parula');
            if p.streamlines && min(size(size2D)) > 2
                L = streamslice(ax,a,b,B.u,B.v,2); set(L,'Color',[1 1 1]*0.45);
            end
            axis(ax,'xy','tight');
            range  = [diff(xlim(ax)) diff(ylim(ax))];      %same arrow length on screen
            onAxes = hypot(B.u/range(1),B.v/range(2))*max(numel(a),numel(b));
            [A,Bb] = meshgrid(a,b); quiver(ax,A,Bb,B.u./onAxes,B.v./onAxes,0,'k'); box(ax,'on');
            cb = colorbar(ax); cb.Label.String = ['Mean vector, ' plots.quantityLabel(p)];
            xlabel(ax,axisNames.(plane(1))); ylabel(ax,axisNames.(plane(2)));
        end
    end
end
