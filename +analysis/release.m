function R = release(tracks,events,info,p)
%RELEASE follows the particles after the field is switched off
%   R.delay    : time (s) between switching off and leaving the trap, for
%                particles that were trapped at that moment
%   R.left     : false if the trace ended before the particle left, so that
%                the delay is only a lower limit
%   R.t        : time bins (s) relative to switching off
%   R.near     : particles per frame near the interface, movies x time,
%                relative to the last second with field
%   R.rows     : cell with the rows in tracks of these particles after release
    held    = events.tStart < p.fieldOff & events.tEnd >= p.fieldOff;
    R.delay = events.tEnd(held)-p.fieldOff;
    R.left  = events.ended(held);

    timeEnd = max(tracks.time);
    edges   = p.fieldOff-1:p.releaseBin:timeEnd;
    near    = abs(tracks.z) <= p.trapHeight;
    R.t     = edges(1:end-1)+p.releaseBin/2-p.fieldOff;
    for i = 1:numel(info.movies)
        n = histcounts(tracks.time(near & tracks.movie == info.movies(i)),edges);
        R.near(i,:) = n/mean(n(R.t < 0));
    end

    traces = unique(events.trace(held));
    R.rows = arrayfun(@(t) find(tracks.trace == t & tracks.time >= p.fieldOff),traces,'UniformOutput',false);
end
