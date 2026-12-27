function p = defaultSettings()
%DEFAULTSETTINGS default value of every setting of the analysis, with its meaning.
%   Change values here for all scripts, or at the top of a script for that
%   script only. All values are saved with the figures.
%   Distances are in nm and times in s, unless stated otherwise.

%% Experiment
p.fieldDelay     = 'release'; % time in the movie when the field is switched on: a value, one per movie, 'release' (found from the release) or 'firstSeen' (first particle seen)
p.fieldOn        = 0;         % after this alignment t = 0 is field on
p.fieldOff       = 10;        % field switched off, so also how long it is on
p.phases         = [0 10];    % limits of the parts with a different field, for example [0 5 10] for 5 s at 7 MHz and then 5 s at 1 MHz
p.releaseMinDrop = 0.1;       % least drop of the share of particles near the interface to accept a release
p.particleRadius = 30e-9;     % m, one value or one per color, for example [30e-9 100e-9]
p.viscosity      = 1e-3;      % Pa.s
p.density        = 19300;     % kg/m^3 (gold), only used for 'accForce'
p.movies         = [];        % movies to analyze, [] = all

%% Output
p.outputFolder   = 'figures'; % folder created next to the data
p.resolution     = 300;       % dpi of the png files
p.saveFig        = true;      % also save MATLAB .fig files
p.showFigures    = false;     % leave the figures open

%% Reconnecting broken traces
p.stitchMissing     = 2;      % max number of missing frames, 0 = do not reconnect
p.stitchDistance    = 400;    % max distance over the gap
p.stitchUnambiguous = true;   % skip a link when there is more than one candidate

%% Alignment of the movies
p.alignXY        = 'pattern'; % 'pattern', 'immobile', 'firstFrames' or 'none'
p.alignZ         = 'immobile';% 'immobile', 'interface', 'firstFrames' or 'none'
p.alignFrames    = 10;        % frames used by 'firstFrames'
p.alignMaxShift  = 2000;      % largest XY shift, keep below half the trap spacing
p.alignBin       = 100;       % pixel size of the maps compared by 'pattern'
p.alignMinScore  = 0.1;       % lowest correlation accepted by 'pattern'
p.alignMinSites  = 3;         % least immobile particles needed by 'immobile'
p.interfaceRange = [300 2000];% where the interface is in the raw z
p.interfaceBin   = 50;        % z bin to find it

%% Excluding particles that do not move from the start
p.immobileExclude  = true;
p.immobileRadius   = 300;     % size of the place they stay in
p.immobileStart    = 1;       % they are there within this time
p.immobilePresence = 0.5;     % and in at least this fraction of the movie
p.immobileBlock    = 0.5;     % time blocks used to calculate that fraction
p.immobileEnd      = 0;       % if > 0, they must also be there in the last seconds of the movie, after the field is off
p.stuckSeen        = 0.25;    % a trapping event at such a place is the immobile particle itself if that is seen separately in less than this fraction of the event
p.immobileInside   = 0.8;     % fraction of a trace that must be at that place

%% Trapping
p.trapCriterion  = 'confined';% 'confined' (stops moving), 'line' (stops, or only slides along a line), 'mask' (over a trapping area) or 'either'
p.trapHeight     = 750;       % max distance to the interface
p.trapMinFrames  = 25;        % least consecutive frames in the trap
p.trapMinFree    = 2;         % frames seen before trapping to count as an arrival
p.trapMaxBreak   = 2;         % frames out of the trap that are ignored
p.confineRadius  = 120;       % RMS XY movement below which a particle is trapped
p.confineFrames  = 15;        % in a window of this many frames
p.lineFrames     = 50;        % the same for 'line', shorter windows give false events
p.trapArray      = true;      % only events at the traps of a regular array count, its position is found from the data
p.arrayPitch     = [5820 5120]; % distance between the traps along X and Y
p.arrayPitchRange= 0.015;     % possible deviation from this distance (fraction)
p.arrayMaxTilt   = 0.06;      % largest tilt of the array (rad)
p.arrayRadius    = [400 900]; % largest distance to a trap along X and Y
p.arrayMargin    = 1.5;       % a trapped particle can move this many times further before it has left
p.arrayDwell     = 2;         % the array is found from the particles that stop for at least this long (s)
p.arrayMinEvents = 8;         % with fewer events the array can not be found, and all events count
p.slideMin       = 1000;      % a particle that travels at least this far along a line is sliding, not trapped
p.slideStop      = 2;         % at a trap that sliding particles pass, shorter stops (s) are not trapping events
p.trapRadius     = 500;       % events closer than twice this are in the same trap
p.trapControl    = 2000;      % the same search is done this far below the interface, to count false events
p.rejoinTime     = 0.5;       % a trapped particle that is lost is still the same event if its trap is never empty for longer than this
p.maskBin        = 200;       % pixel of the trap mask
p.maskFactor     = 3;         % density in a trap relative to the median density
p.maskMinArea    = 4;         % pixels
p.rateBin        = 1;         % time bin of the trapping rate
p.arrivalsOnly   = false;     % true: only count particles seen moving before they are trapped
p.dwellBin       = 0.25;      % time bin of the time in the trap
p.releaseBin     = 0.1;       % time bin after the field is switched off
p.singleTrapRange= 5000;      % XY range of the plot with all events as one trap
p.approachTime   = 0.5;       % time shown before and after trapping
p.approachBin    = 0.02;

%% Traces
p.traceMinFrames = 10;        % shortest trace that is used
p.traceFraction  = 1;         % fraction of the traces to plot
p.timeColor      = 'relative';% 'relative' or 'elapsed' in each trace, or 'movie'
p.traceLimits    = [];        % [xmin xmax ymin ymax zmin zmax] in um, [] = all
p.lineWidth      = 0.5;
p.selectedTraces = [];        % trace numbers to show, [] = the longest ones
p.nExamples      = 5;         % number of examples
p.makeMovie      = false;     % animated gif of the traces
p.movieFrames    = [1 200];   % first and last frame of the gif
p.movieTail      = 20;        % frames shown behind each particle
p.movieRate      = 20;        % frames per second

%% Density and concentration
p.zRange            = [-4000 500];  % z range relative to the interface
p.densityBinXY      = 200;
p.sliceThickness    = 750;    % thickness of the slices of the 3D histogram
p.densityPercentile = 99;     % upper end of the color scale
p.surfaceBin        = [400 200]; % XY and z bin of the 3D surface
p.surfacePercentile = 90;     % the surface holds the bins above this percentile
p.heatmapBinT       = 0.1;
p.heatmapBinZ       = 100;
p.heatmapPercentile = 99;
p.profileBinT       = 1;
p.profileBinZ       = 200;
p.controlFolder     = '';     % folder with control movies (particle.mat), '' = none
p.controlVolume     = [];     % um^3 imaged in the control movies

%% Velocity and force
p.quantity       = 'speed';   % 'speed', 'dragForce' or 'accForce'
p.fieldWindow    = [];        % time window that is used, [] = while the field is on
p.fieldPlanes    = {'xy','xz','yz'};
p.fieldAngle     = 0;         % degrees, rotation around z before averaging
p.fieldBinXY     = 2000;
p.fieldBinZ      = 250;
p.trapFieldBin   = [250 250]; % distance and z bin around a trap
p.fieldMinCount  = 30;        % least vectors in a bin
p.streamlines    = true;
p.maxArrows      = 2000;      % arrows in the 3D plot
p.arrowLength    = 1000;      % length of the largest arrow
p.violinBins     = 60;

%% Comparison of conditions
p.compareBinT    = 0.1;       % time bin
p.bulkRange      = [-2500 -1000]; % z range where the concentration of free particles is measured
p.bulkTime       = 0.1;       % in this time after the field is switched on, short because strong traps empty the liquid within a second
p.releaseMargin  = 0.5;       % particles in a trap this long before the field is off are followed after it
p.stuckTime      = 2;         % a particle still in the trap this long after the field is off is stuck

%% Two colors
p.colorAlign     = 'pattern'; % 'pattern', 'immobile', 'fixed' or 'none'
p.colorShift     = [0 0];     % X and Y offset of color 2, for 'fixed'
p.ghostLeak      = 'auto';    % part of the intensity of color 2 that is seen in channel 1: 'auto', a value, or 0 = do not correct
p.ghostDistance  = 300;       % a ghost is within this distance of the color 2 particle
p.ghostFrames    = 5;         % color 2 may be missed in this many frames
p.ghostPresence  = 0.5;       % in at least this fraction of the trace
p.ghostFactor    = 1.5;       % brighter than this times the leak is a real particle
p.ghostMinShare  = 0.02;      % 'auto' only corrects when more than this fraction of the traces is always together with color 2
p.chanceShift    = 3000;      % displacement used to estimate accidental pairs

%% Two colors near the interface
p.wallBinT       = 0.5;       % time bin
p.wallLag        = 15;        % longest interval (frames) of the distance covered along X and Y

%% Sequence of particles in one trap (bits)
p.bitMinFrames   = 25;        % least localizations at one intensity level
p.bitStep        = 0.4;       % least intensity of a particle in a trap, relative to a free particle of that color
p.bitRelative    = 0.2;       % least step relative to the intensity already in the trap
p.bitNoise       = 1.5;       % and relative to the noise
p.bitTogether    = 0.1;       % colors that arrive within this time arrive together, written 1+2
p.bitGap         = 0.3;       % a particle that is not seen for longer than this has left the trap (alone in a trap, it is never missed that long)
p.bitMask        = 1500;      % but time with another moving particle of the same color within this distance does not count, it can hide the trapped one,
p.bitHidden      = 1;         % at most this long
p.bitOverlap     = 0.25;      % particles only form a sequence if they are in the trap together for at least this long
p.bitRange       = 4000;      % distance to the trap shown in the examples
p.bitApproach    = 1;         % an arrival is confirmed if a particle is tracked into the trap within this time
end
