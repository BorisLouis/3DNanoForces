%% Trapping events, rates, all events as one trap, and release
clear; close all;

%% User input (all other settings are in defaultSettings.m)
file = 'C:\Data\trackResults.mat';

p = defaultSettings();
p.fieldOff      = 10;           % s
p.trapCriterion = 'confined';   % 'confined', 'mask' or 'either'
p.trapHeight    = 750;          % nm from the interface
p.trapMinFrames = 15;           % least consecutive frames in the trap
p.rateBin       = 1;            % s

%% Analysis
data = prep.prepareTracks(file,p);
data = pipeline.trapping(data,p);
io.saveSettings(data,p);
