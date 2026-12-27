function [S,masked] = trapSignal(data,trap,c,p)
%TRAPSIGNAL signal of color c in one trap
%   S : table with one row per frame in which the color is seen
%       time, intensity (localizations of the same frame added up, NaN if it
%       could not be measured) and leak (what can be left of color 2 after
%       the correction, a weaker signal in channel 1 cannot be trusted)
%   masked : times at which another moving particle of this color is close to
%       the trap, so that the one in the trap can be missed
%   Immobile particles and possible ghosts are included, because a trapped
%   particle can be mistaken for one of them.
    [S,masked] = signal(data(c),trap,p);
    S.leak = zeros(height(S),1);
    leak   = data(1).info.ghosts.leak;
    if c == 1 && leak > 0 && ~isempty(S)
        other = signal(data(2),trap,p); other = other(~isnan(other.intensity),:);
        if height(other) < 2, return, end
        smooth = movmedian(other.intensity,5);
        at     = interp1(other.time,(1:height(other))',S.time,'nearest','extrap');
        close  = abs(other.time(at)-S.time) <= p.bitGap;
        S.intensity(close) = S.intensity(close)-leak*smooth(at(close));
        S.leak(close)      = (p.ghostFactor-1)*leak*smooth(at(close));
    end
end

function [S,masked] = signal(d,trap,p)
    parts = {d.tracks,d.immobile,d.ghosts};
    parts = cellfun(@(T) T(T.movie == trap.movie & hypot(T.x-trap.x,T.y-trap.y) <= p.bitMask,:),parts,'UniformOutput',false);
    moves = [true(height(parts{1}),1); false(height(parts{2}),1); true(height(parts{3}),1)];
    T     = vertcat(parts{:});
    in    = abs(T.z) <= p.trapHeight & hypot(T.x-trap.x,T.y-trap.y) <= p.trapRadius;
    masked = unique(T.time(~in & moves));
    T     = T(in,:);
    [frame,~,n] = unique(T.frame);
    total = accumarray(n,T.intensity,[numel(frame) 1],@(v) sum(v,'omitnan'));
    total(total == 0) = NaN;
    S = table(accumarray(n,T.time,[numel(frame) 1],@min),total,'VariableNames',{'time','intensity'});
end
