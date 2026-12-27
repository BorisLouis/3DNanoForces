function R = summarize(data,p)
%SUMMARIZE numbers per movie that are used to compare conditions
%   R.t       : time (s) while the field is on
%   R.events  : cumulative trapping events, movies x time
%   R.filled  : cumulative number of traps that caught at least one particle
%   R.trapped : particles in traps at the same time
%   R.sliding : particles that slide along a line at the same time
%   R.near    : particles near the interface, without the immobile ones
%   R.bulk    : concentration (particles per 1000 um^3) away from the
%               interface in the first p.bulkTime seconds, one per movie
%   R.rate    : events/s, R.dwell : median observed time in the trap (s)
%   R.held    : particles in traps p.releaseMargin before the field is off, and
%   R.stuck   : the fraction of them that is still there after p.stuckTime
    E   = data.events; T = data.tracks; movies = data.info.movies;
    R.t = p.fieldOn:p.compareBinT:p.fieldOff;
    n   = numel(movies);
    [R.events,R.filled,R.trapped,R.sliding,R.near] = deal(zeros(n,numel(R.t)));
    [R.bulk,R.dwell,R.held,R.stuck]      = deal(NaN(n,1));
    deep   = T.z >= p.bulkRange(1) & T.z <= p.bulkRange(2);
    volume = prod(diff(data.info.fieldOfView))*diff(p.bulkRange)*1e-9/1000;
    for i = 1:n
        e = E(E.movie == movies(i),:); in = T.movie == movies(i);
        R.events(i,:)  = sum(e.tStart <= R.t,1);
        first          = accumarray(e.trap,e.tStart,[],@min,NaN);
        R.filled(i,:)  = sum(first <= R.t,1);
        slide          = data.slides(data.slides.movie == movies(i),:);
        R.sliding(i,:) = sum(slide.tStart <= R.t & slide.tEnd >= R.t,1);
        R.trapped(i,:) = sum(e.tStart <= R.t & e.tEnd >= R.t,1);
        near           = in & abs(T.z) <= p.trapHeight;
        edges          = [R.t R.t(end)+p.compareBinT];
        R.near(i,:)    = histcounts(T.time(near),edges)./max(1,histcounts(unique(T.time(in)),edges));
        early          = in & deep & T.time >= p.fieldOn & T.time < p.fieldOn+p.bulkTime;
        R.bulk(i)      = sum(early)*data.info.frameTime/p.bulkTime/volume;
        R.dwell(i)     = median(e.tEnd-e.tStart);
        held           = e.tStart < p.fieldOff-p.releaseMargin & e.tEnd >= p.fieldOff-p.releaseMargin;
        R.held(i)      = sum(held);
        R.stuck(i)     = mean(e.tEnd(held) >= p.fieldOff+p.stuckTime);
    end
    R.near(:,end) = R.near(:,end-1);                       %the last bin is after switching off
    R.rate = R.events(:,end)/(p.fieldOff-p.fieldOn);
end
