function data = registerColors(data,p)
%REGISTERCOLORS moves color 2 onto color 1
%   XY : one offset for all movies, because the device is the same in both
%        channels. p.colorAlign is 'pattern' or 'immobile' (estimated from
%        the data), 'fixed' (uses p.colorShift, in nm) or 'none'.
%   Z  : the interface is at z = 0 in both colors
%   The offset is stored in data(2).info.colorShift.
    if strcmp(p.colorAlign,'fixed')
        shift = p.colorShift;
    else
        all = arrayfun(@(d) [d.tracks; d.immobile],data,'UniformOutput',false);
        [shift,score,ok] = prep.estimateShift(all{1},all{2},...
            data(1).info.immobileSites,data(2).info.immobileSites,p.colorAlign,p);
        if ~ok, warning('No clear XY offset between the colors (score %.2f), color 2 is not shifted',score); end
    end
    for name = {'tracks','immobile'}
        data(2).(name{1}).x = data(2).(name{1}).x+shift(1);
        data(2).(name{1}).y = data(2).(name{1}).y+shift(2);
    end
    data(2).info.immobileSites.x = data(2).info.immobileSites.x+shift(1);
    data(2).info.immobileSites.y = data(2).info.immobileSites.y+shift(2);
    data(1).info.colorShift = [0 0];
    data(2).info.colorShift = shift;
    fprintf('Color 2 is moved by %.0f nm in X and %.0f nm in Y\n',shift);

    if ismember(p.alignZ,{'none','firstFrames'})           %otherwise z = 0 is already the interface
        q = p; q.alignZ = 'interface';
        for c = 1:2
            z = prep.findInterface(data(c).tracks,data(c).info.immobileSites,q);
            data(c).tracks.z   = data(c).tracks.z-z;
            data(c).immobile.z = data(c).immobile.z-z;
            data(c).info.immobileSites.z = data(c).info.immobileSites.z-z;
        end
    end
end
