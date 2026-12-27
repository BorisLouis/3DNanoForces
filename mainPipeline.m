%% Whole analysis of a dataset with one color
clear; close all;

%% User input (all other settings are in defaultSettings.m)
file = 'C:\Data\trackResults.mat';

p = defaultSettings();
p.particleRadius = 30e-9;       % m
p.fieldOff       = 10;          % s

%% Analysis
data = pipeline.oneColor(file,p);
