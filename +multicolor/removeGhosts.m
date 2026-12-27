function data = removeGhosts(data,p)
%REMOVEGHOSTS removes particles of color 2 that are also visible in channel 1
%   A bright particle of color 2 can leak into channel 1, where it is
%   tracked as if it were a particle of color 1. A trace of color 1 is such
%   a ghost if
%       a particle of color 2 is within p.ghostDistance in at least
%       p.ghostPresence of its frames, and
%       its intensity relative to that particle is not more than p.ghostFactor
%       times the leak.
%   A real particle of color 1 on top of one of color 2 is brighter than the
%   leak and is kept.
%   p.ghostLeak : intensity in channel 1 / intensity in channel 2, 'auto'
%       (median of the traces that are always together) or 0 to keep all.
%   data(1).info.ghosts holds the leak and the number of removed traces,
%   data(1).ghosts the removed traces.
    data(1).info.ghosts = struct('leak',0,'removed',0,'traces',numel(unique(data(1).tracks.trace)));
    for c = 1:2, data(c).ghosts = data(c).tracks([],:); end
    if isequal(p.ghostLeak,0), return, end
    A = data(1).tracks; B = [data(2).tracks; data(2).immobile];
    ratio   = intensityRatio(A,B(~isnan(B.intensity),:),p);
    [~,~,n] = analysis.traceLimits(A.trace);
    present = accumarray(n,~isnan(ratio),[],@mean);
    ratio   = accumarray(n,ratio,[],@(v) median(v,'omitnan'));
    leak    = p.ghostLeak;
    if ~isnumeric(leak)
        long = accumarray(n,1) >= p.traceMinFrames;
        pair = long & present >= 0.8;
        %without leaking there are hardly any traces that are always together
        if mean(pair(long)) < p.ghostMinShare, return, end
        leak = median(ratio(pair),'omitnan');
    end
    ghost = present >= p.ghostPresence & ratio <= p.ghostFactor*leak;
    data(1).info.ghosts.leak    = leak;
    data(1).info.ghosts.removed = sum(ghost);
    data(1).tracks = A(~ghost(n),:);
    data(1).ghosts = A(ghost(n),:);
    fprintf(['%.0f%% of the intensity of color 2 leaks into channel 1: %d of %d traces of color 1 ' ...
        'are particles of color 2 and are removed\n'],100*leak,sum(ghost),numel(ghost));
end

function ratio = intensityRatio(A,B,p)
    %for every localization of color 1: its intensity relative to the closest
    %color 2 particle, NaN if there is none. Color 2 may be missed in a few frames
    ratio = NaN(height(A),1); closest = p.ghostDistance*ones(height(A),1);
    for m = unique(A.movie)'
        ia = find(A.movie == m); ib = find(B.movie == m);
        rows = accumarray(B.frame(ib)+p.ghostFrames+1,ib,[max([A.frame(ia); B.frame(ib)])+2*p.ghostFrames+1 1],@(v) {v});
        for i = ia'
            for shift = 0:p.ghostFrames
                f = A.frame(i)+p.ghostFrames+1;
                j = [rows{f-shift}; rows{f+shift}];
                if isempty(j), continue, end
                [d,k] = min(hypot(B.x(j)-A.x(i),B.y(j)-A.y(i)));
                if d <= closest(i)
                    closest(i) = d; ratio(i) = A.intensity(i)/B.intensity(j(k)); break
                end
            end
        end
    end
end
