%% Whole analysis of a dataset with two colors, compared side by side
clear; close all;

%% User input (all other settings are in defaultSettings.m)
files = {'C:\Data\trackResults1.mat','C:\Data\trackResults2.mat'};
names = {'color 1','color 2'};  % names in the figures

p = defaultSettings();
p.particleRadius = [30e-9 30e-9]; % m, color 1 and color 2
p.fieldOff       = 10;          % s, time the field is on
p.phases         = [0 10];      % s, [0 5 10] if the field changes after 5 s
p.colorAlign     = 'pattern';   % 'pattern', 'immobile', 'fixed' or 'none'

%% Analysis of both colors
data = multicolor.prepareColors(files,names,p);
io.saveFigure(plots.alignmentCheck(data,p),data,'alignment',p);
pipeline.traces(data,p);
pipeline.density(data,p);
data = pipeline.trapping(data,p);
data = pipeline.velocityField(data,p);

%% Which color is captured, and the order of the particles in each trap
[traps,bits] = pipeline.compareColors(data,p);
io.saveSettings(data,p);
