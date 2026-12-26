function name = outputName(data,description,p)
%OUTPUTNAME gives the full path (no extension) of an output of these data
    folder = fullfile(data(1).info.folder,p.outputFolder);
    if ~isfolder(folder), mkdir(folder); end
    sets = arrayfun(@(d) d.info.name,data,'UniformOutput',false);
    name = fullfile(folder,[strjoin(sets,'_vs_') '_' description]);
end
