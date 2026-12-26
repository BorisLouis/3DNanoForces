function density(data,p)
%DENSITY makes and saves all density and concentration figures
    io.saveFigure(plots.densitySlices(data,p),data,'histogram3D_slices',p);
    io.saveFigure(plots.interfaceMap(data,p),data,'histogram3D_interface',p);
    io.saveFigure(plots.surface3D(data,p),data,'density_surface3D',p);
    io.saveFigure(plots.heatmapZT(data,p,false),data,'heatmap_Z_time_concentration',p);
    io.saveFigure(plots.heatmapZT(data,p,true),data,'heatmap3D_Z_time_concentration',p);
    io.saveFigure(plots.concentrationProfiles(data,p),data,'concentration_profiles',p);
    if ~isempty(p.controlFolder)
        C = analysis.controlConcentration(p.controlFolder,p.controlVolume);
        io.saveFigure(plots.controlConcentration(C,p),data,'concentration_control',p);
    end
end
