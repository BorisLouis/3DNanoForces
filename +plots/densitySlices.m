function fig = densitySlices(data,p)
%DENSITYSLICES localization density at different heights, one row per dataset
    limits = plots.commonLimits(data,p);
    H   = arrayfun(@(d) analysis.density3D(d.tracks,p.densityBinXY,p.sliceThickness,limits),data);
    n   = numel(H(1).z)-1;
    top = -inf;
    for d = 1:numel(data)
        H(d).counts = H(d).counts/numel(data(d).info.movies);
        top = max(top,prctile(H(d).counts(H(d).counts > 0),p.densityPercentile));
    end
    [fig,tl] = plots.newFigure(numel(data),n,p,[230 340]);
    for d = 1:numel(data)
        for k = 1:n
            ax = nexttile(tl);
            imagesc(ax,H(d).x([1 end])/1000,H(d).y([1 end])/1000,H(d).counts(:,:,k),[0 top]);
            axis(ax,'image','xy');
            title(ax,sprintf('%.1f to %.1f \\mum',H(d).z(k)/1000,H(d).z(k+1)/1000));
            if k == 1, ylabel(ax,[data(d).info.label ', Y (um)'],'Interpreter','none'); end
        end
    end
    colormap(fig,'hot');
    cb = colorbar(ax); cb.Label.String = 'Localizations per bin and movie';
    xlabel(tl,'X (\mum)'); title(tl,'Localization density, z = 0 is the interface');
end
