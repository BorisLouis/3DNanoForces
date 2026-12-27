function events = dropStuck(events,data,p)
%DROPSTUCK removes trapping events that are an immobile particle seen again
%   A trace that is partly on an immobile site is not excluded by
%   prep.excludeImmobile, for instance if it jumps to a passing particle.
%   An event on such a site is the immobile particle itself if that particle
%   is not seen separately at the same time, and the event is not brighter.
    sites = data.info.immobileSites; I = data.immobile; T = data.tracks;
    stuck = false(height(events),1);
    for i = 1:height(events)
        e = events(i,:);
        if ~any(sites.movie == e.movie & hypot(sites.x-e.x,sites.y-e.y) <= p.trapRadius), continue, end
        at     = I.movie == e.movie & hypot(I.x-e.x,I.y-e.y) <= p.trapRadius;
        during = at & I.time >= e.tStart & I.time <= e.tEnd;
        seen   = numel(unique(I.frame(during)))*data.info.frameTime/(e.tEnd-e.tStart);
        light  = median(T.intensity(e.firstRow:e.lastRow),'omitnan')/median(I.intensity(at),'omitnan');
        stuck(i) = seen < p.stuckSeen & ~(light > 1+p.bitStep);
    end
    events = events(~stuck,:);
end
