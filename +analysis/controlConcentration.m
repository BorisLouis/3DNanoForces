function C = controlConcentration(folder,volume)
%CONTROLCONCENTRATION concentration in control movies without field
%   folder : has one subfolder per movie, each with a particle.mat file
%   volume : imaged volume in um^3
%   C      : table with the mean and std over the frames of each movie, in
%            particles per 1000 um^3
    files = dir(fullfile(folder,'*','particle.mat'));
    assert(~isempty(files),'No particle.mat found in the subfolders of %s',folder);
    C = table({files.folder}',zeros(numel(files),1),zeros(numel(files),1),...
        'VariableNames',{'movie','mean','std'});
    for i = 1:numel(files)
        S = load(fullfile(files(i).folder,files(i).name),'particle');
        c = double(S.particle.nParticles)/(volume/1000);
        C.mean(i) = mean(c); C.std(i) = std(c);
    end
end
