function fig = concentrationProfiles(data,p)
%CONCENTRATIONPROFILES concentration against height, one line per time bin
    [first,last] = analysis.commonTime(data);
    [fig,tl] = plots.newFigure(1,numel(data),p);
    for d = 1:numel(data)
        C  = analysis.concentrationZT(data(d).tracks,data(d).info,p.profileBinT,p.profileBinZ,p.zRange,[first last]);
        ax = nexttile(tl); hold(ax,'on'); n = size(C.map,2);
        set(ax,'ColorOrder',parula(n)); colormap(ax,parula(n));
        plot(ax,(C.z(1:end-1)+p.profileBinZ/2)/1000,C.map,'-o','MarkerSize',3);
        clim(ax,C.t([1 end])); cb = colorbar(ax); cb.Label.String = 'Time since field on (s)';
        xlabel(ax,'Z (\mum), interface at 0'); ylabel(ax,'Particles per 1000 \mum^3'); box(ax,'on');
        title(ax,data(d).info.label,'Interpreter','none');
    end
end
