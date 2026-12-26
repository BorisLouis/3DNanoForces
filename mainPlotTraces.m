%% Traces in 3D with time color coding, single traces and trace movie
clear; close all;

%% User input (all other settings are in defaultSettings.m)
file = 'C:\Data\trackResults.mat';

p = defaultSettings();
p.traceMinFrames = 10;          % shortest trace to plot
p.traceFraction  = 1;           % fraction of the traces to plot
p.timeColor      = 'relative';  % 'relative', 'elapsed' or 'movie'
p.selectedTraces = [];          % trace numbers, [] = the longest ones
p.makeMovie      = false;       % animated gif

%% Analysis
data = prep.prepareTracks(file,p);
pipeline.traces(data,p);
io.saveSettings(data,p);
