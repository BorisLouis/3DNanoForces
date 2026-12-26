%% Whole analysis of a dataset with one color
clear; close all;

%% User input (all other settings are in defaultSettings.m)
file = 'C:\Data\trackResults.mat';

p = defaultSettings();
p.particleRadius = 30e-9;       % m
p.fieldOff       = 10;          % s

%% Analysis
data = prep.prepareTracks(file,p);
io.saveFigure(plots.alignmentCheck(data,p),data,'alignment',p);
pipeline.traces(data,p);
pipeline.density(data,p);
data = pipeline.trapping(data,p);
data = pipeline.velocityField(data,p);
io.exportHdf5(data,p);
io.saveSettings(data,p);
