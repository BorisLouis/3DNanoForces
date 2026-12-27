%% Same analysis for many one-color datasets, and comparison of the conditions
clear; close all;

%% User input (all other settings are in defaultSettings.m)
folder     = 'C:\Data\SingleColor'; % its subfolders hold the datasets, see io.findDatasets for their names
allFigures = true;                  % false: only the comparison, much faster

p = defaultSettings();
p.fieldOff    = 20;             % s
p.fieldDelay  = 'firstSeen';    % nothing is visible before the field is switched on
p.immobileEnd = 1;              % s
p.trapCriterion = 'line';       % at some voltages and frequencies particles slide along lines

%% Analysis of every dataset
sets = io.findDatasets(folder);
for i = 1:height(sets)
    p.particleRadius = sets.diameter(i)/2*1e-9;
    if allFigures, data = pipeline.oneColor(sets.file(i),p); else, data = pipeline.trapping(prep.prepareTracks(sets.file(i),p),p); end
    results(i) = analysis.summarize(data,p); %#ok<SAGROW>
end

%% Comparison
pipeline.compareConditions(sets,results,folder,p);
