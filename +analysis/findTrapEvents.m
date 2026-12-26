function events = findTrapEvents(tracks,mask,p)
%FINDTRAPEVENTS finds when and where particles get trapped at the interface
%   A particle is trapped while it is within p.trapHeight of the interface
%   and, depending on p.trapCriterion:
%       'confined' it stays within p.confineRadius (it stopped moving)
%       'mask'     it is over a trapping area, see analysis.trapMask
%       'either'   one of both
%   for at least p.trapMinFrames frames. Interruptions of up to
%   p.trapMaxBreak frames are bridged. A particle that is trapped again
%   within p.rejoinTime without leaving the interface, for instance while it
%   slides along an electrode, stays one event at its first position.
%   events : table with one row per event
%       trace, movie, x, y, z (median while first trapped, nm), tStart, tEnd (s)
%       arrival : true if the particle was seen moving before it was trapped.
%                 False if its trace starts inside the trap.
%       ended   : true if the particle was seen leaving
%       firstRow, lastRow : rows in tracks
    T = tracks;
    near     = abs(T.z) <= p.trapHeight;
    confined = isConfined(T,p);
    switch p.trapCriterion
        case 'confined', inTrap = near & confined;
        case 'mask',     inTrap = near & overMask(T,mask);
        case 'either',   inTrap = near & (confined | overMask(T,mask));
        otherwise, error('Unknown trapping criterion: %s',p.trapCriterion);
    end

    [first,last] = analysis.traceLimits(T.trace);
    rows = zeros(0,5);                                     %[start, end, arrival, ended, end of first part]
    for i = find(last-first+1 >= p.trapMinFrames)'
        in   = inTrap(first(i):last(i));
        in   = ~bwareaopen(~in,p.trapMaxBreak+1) | in;     %bridge short interruptions
        in([1 end]) = inTrap([first(i) last(i)]);
        edge = diff([false; in; false]);
        on   = find(edge == 1); off = find(edge == -1)-1;
        long = off-on+1 >= p.trapMinFrames;
        on   = on(long); off = off(long); part = off;
        time = T.time(first(i):last(i)); away = cumsum(~near(first(i):last(i)));
        for k = numel(on):-1:2                             %join parts of the same event
            if time(on(k))-time(off(k-1)) <= p.rejoinTime && away(on(k)) == away(off(k-1))
                off(k-1) = off(k); on(k) = []; off(k) = []; part(k) = [];
            end
        end
        rows = [rows; first(i)-1+[on off], on > p.trapMinFree, off < numel(in)-p.trapMinFree, first(i)-1+part]; %#ok<AGROW>
    end

    n      = size(rows,1);
    events = table('Size',[n 11],'VariableTypes',[repmat({'double'},1,7) {'logical','logical','double','double'}],...
        'VariableNames',{'trace','movie','x','y','z','tStart','tEnd','arrival','ended','firstRow','lastRow'});
    for i = 1:n
        r = rows(i,1):rows(i,5);
        events(i,:) = {T.trace(r(1)),T.movie(r(1)),median(T.x(r)),median(T.y(r)),median(T.z(r)),...
            T.time(rows(i,1)),T.time(rows(i,2)),logical(rows(i,3)),logical(rows(i,4)),rows(i,1),rows(i,2)};
    end
    events = events(events.tStart >= p.fieldOn & events.tStart <= p.fieldOff,:);
    events = rejoinEvents(events,p);
end

function confined = isConfined(T,p)
    %RMS distance to the local mean position in a moving window
    confined     = false(height(T),1);
    [first,last] = analysis.traceLimits(T.trace);
    for i = find(last-first+1 >= p.trapMinFrames)'
        r = first(i):last(i);
        s = sqrt(movvar(T.x(r),p.confineFrames,1)+movvar(T.y(r),p.confineFrames,1));
        still = s <= p.confineRadius;
        %all frames of a window in which the particle did not move
        confined(r) = movmax(still,min(p.confineFrames,numel(r))) & ...
            hypot(T.x(r)-movmedian(T.x(r),p.confineFrames),T.y(r)-movmedian(T.y(r),p.confineFrames)) <= 2*p.confineRadius;
    end
end

function in = overMask(T,mask)
    ix = discretize(T.x,mask.x); iy = discretize(T.y,mask.y);
    ok = ~isnan(ix) & ~isnan(iy);
    in = false(height(T),1);
    in(ok) = mask.image(sub2ind(size(mask.image),iy(ok),ix(ok)));
end

function events = rejoinEvents(events,p)
    %an event without arrival, at the place where another particle just
    %disappeared, is the same particle seen again
    events = sortrows(events,{'movie','tStart'});
    keep   = true(height(events),1);
    for i = 1:height(events)
        if events.arrival(i), continue, end
        j = find(keep & events.movie == events.movie(i) & ~events.ended & (1:height(events))' < i & ...
            events.tStart(i)-events.tEnd >= 0 & events.tStart(i)-events.tEnd <= p.rejoinTime & ...
            hypot(events.x-events.x(i),events.y-events.y(i)) <= p.trapRadius,1,'last');
        if ~isempty(j)
            keep(i)         = false;
            events.tEnd(j)  = events.tEnd(i);
            events.ended(j) = events.ended(i);
        end
    end
    events = events(keep,:);
end
