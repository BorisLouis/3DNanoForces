%% Speed or force: 3D vectors, maps, distribution, field around a trap
clear; close all;

%% User input (all other settings are in defaultSettings.m)
file = 'C:\Data\trackResults.mat';

p = defaultSettings();
p.quantity       = 'speed';     % 'speed', 'dragForce' or 'accForce'
p.particleRadius = 30e-9;       % m
p.fieldWindow    = [0 10];      % s
p.fieldAngle     = 0;           % degrees, to look along tilted electrodes

%% Analysis
data = prep.prepareTracks(file,p);
data = pipeline.trapping(data,p);
data = pipeline.velocityField(data,p);
io.saveSettings(data,p);
