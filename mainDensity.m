%% 3D histogram, heatmap of z, time and concentration, and profiles
clear; close all;

%% User input (all other settings are in defaultSettings.m)
file = 'C:\Data\trackResults.mat';

p = defaultSettings();
p.densityBinXY   = 200;         % nm
p.sliceThickness = 750;         % nm
p.heatmapBinT    = 0.1;         % s
p.heatmapBinZ    = 100;         % nm
p.controlFolder  = '';          % control movies without field, '' = none

%% Analysis
data = prep.prepareTracks(file,p);
pipeline.density(data,p);
io.saveSettings(data,p);
