function data = oneColor(file,p)
%ONECOLOR whole analysis of one dataset with one color, saves all figures
    data = prep.prepareTracks(file,p);
    io.saveFigure(plots.alignmentCheck(data,p),data,'alignment',p);
    pipeline.traces(data,p);
    pipeline.density(data,p);
    data = pipeline.trapping(data,p);
    data = pipeline.velocityField(data,p);
    io.exportHdf5(data,p);
    io.saveSettings(data,p);
end
