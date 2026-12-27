function S = trapSignal(data,trap,c,p)
%TRAPSIGNAL intensity of color c in one trap: table with time and intensity
%   Localizations of the same frame are added up. In channel 1 the part that
%   leaks from color 2 is subtracted (data(1).info.ghosts.leak).
    S = signal(data(c),trap,p);
    if c == 1 && data(1).info.ghosts.leak > 0 && ~isempty(S)
        other = signal(data(2),trap,p);
        if height(other) < 2, return, end
        smooth = movmedian(other.intensity,5);
        leak   = interp1(other.time,smooth,S.time,'nearest');
        close  = abs(interp1(other.time,other.time,S.time,'nearest')-S.time) <= p.bitGap;
        S.intensity(close) = S.intensity(close)-data(1).info.ghosts.leak*leak(close);
    end
end

function S = signal(d,trap,p)
    T = d.tracks;
    T = T(T.movie == trap.movie & abs(T.z) <= p.trapHeight & ~isnan(T.intensity) & ...
        hypot(T.x-trap.x,T.y-trap.y) <= p.trapRadius,:);
    [frame,~,n] = unique(T.frame);
    S = table(accumarray(n,T.time,[numel(frame) 1],@min),accumarray(n,T.intensity,[numel(frame) 1]),...
        'VariableNames',{'time','intensity'});
end
