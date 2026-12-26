function R = trappingRate(events,movies,p)
%TRAPPINGRATE trapping events per second and cumulative events, per movie
%   R.t    : centers of the time bins (s)
%   R.rate : movies x time (events/s), R.cumulative : movies x time
    edges  = p.fieldOn:p.rateBin:p.fieldOff;
    counts = zeros(numel(movies),numel(edges)-1);
    for i = 1:numel(movies)
        counts(i,:) = histcounts(events.tStart(events.movie == movies(i)),edges);
    end
    R.t          = edges(1:end-1)+p.rateBin/2;
    R.edges      = edges;
    R.rate       = counts/p.rateBin;
    R.cumulative = cumsum(counts,2);
end
