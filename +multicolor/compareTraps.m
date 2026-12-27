function [traps,bits] = compareTraps(data,p)
%COMPARETRAPS lists the traps of each movie with the colors found in them
%   Events of both colors at most 2 x p.trapRadius apart are in one trap.
%   traps : table with one row per trap and movie
%       kind : 'only color 1', 'only color 2', 'both together' (at the same
%              time) or 'both in turn' (at different times)
%       overlap : time (s) in which both colors are in the trap
%       sequence, nBits, kept : see multicolor.trapSequences
%   bits  : every arrival and loss in these traps
    E     = [data(1).events; data(2).events];
    traps = table('Size',[0 5],'VariableTypes',{'double','double','double','string','double'},...
        'VariableNames',{'movie','x','y','kind','overlap'});
    for m = data(1).info.movies
        [~,place] = analysis.groupTraps(E(E.movie == m,{'x','y'}),p);
        for t = 1:height(place), traps(end+1,:) = {m,place.x(t),place.y(t),"",0}; end %#ok<AGROW>
    end
    [traps,bits] = multicolor.trapSequences(traps,data,p);

    grid = p.fieldOn:data(1).info.frameTime:p.fieldOff;
    for i = 1:height(traps)
        n = [multicolor.countInTrap(bits(bits.row == i & bits.color == 1,:),grid)
             multicolor.countInTrap(bits(bits.row == i & bits.color == 2,:),grid)] > 0;
        traps.overlap(i) = sum(all(n,1))*data(1).info.frameTime;
        if ~any(n(:)),               traps.kind(i) = "";
        elseif ~any(n(2,:)),         traps.kind(i) = "only color 1";
        elseif ~any(n(1,:)),         traps.kind(i) = "only color 2";
        elseif traps.overlap(i) > 0, traps.kind(i) = "both together";
        else,                        traps.kind(i) = "both in turn";
        end
    end
    %traps without a lasting signal while the field is on are left out
    keep = find(traps.kind ~= "");
    [in,row] = ismember(bits.row,keep); bits = bits(in,:); bits.row = row(in);
    traps    = traps(keep,:);
end
