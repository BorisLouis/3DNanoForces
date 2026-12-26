function fig = interfaceMap(data,p)
%INTERFACEMAP density close to the interface while the field is on. Two
%datasets are also shown on top of each other (magenta and green).
    n = numel(data); im = cell(1,n);
    limits = plots.commonLimits(data,p);
    limits(:,3) = [-p.trapHeight; p.trapHeight-1];
    for d = 1:n
        T = data(d).tracks; T = T(T.time >= p.fieldOn & T.time <= p.fieldOff,:);
        H = analysis.density3D(T,p.densityBinXY,2*p.trapHeight,limits);
        im{d} = H.counts(:,:,1)/numel(data(d).info.movies);
    end
    top = cellfun(@(I) prctile(I(I > 0),p.densityPercentile),im);
    [fig,tl] = plots.newFigure(1,n+(n == 2),p);
    for d = 1:n
        ax = nexttile(tl); imagesc(ax,H.x([1 end])/1000,H.y([1 end])/1000,im{d},[0 top(d)]);
        axis(ax,'image','xy'); colormap(ax,'hot'); cb = colorbar(ax); cb.Label.String = 'Localizations per bin and movie';
        title(ax,data(d).info.label,'Interpreter','none'); xlabel(ax,'X (\mum)'); ylabel(ax,'Y (\mum)');
    end
    if n == 2
        a = min(im{1}/top(1),1); b = min(im{2}/top(2),1);
        ax = nexttile(tl); image(ax,H.x([1 end])/1000,H.y([1 end])/1000,cat(3,a,b,a));
        axis(ax,'image','xy'); title(ax,'Overlay: 1 magenta, 2 green, both white'); xlabel(ax,'X (\mum)');
    end
end
