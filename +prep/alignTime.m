function data = alignTime(data,p)
%ALIGNTIME puts t = 0 at the moment the field is switched on, in every movie
%   p.fieldDelay : time (s) in the movie at which the field is switched on.
%       One value, one value per movie, or
%       'release'   found from the moment particles leave the interface,
%                   which is p.fieldOff after switching on
%       'firstSeen' the first localization in the movie, for recordings in
%                   which nothing is visible before the field is switched on
%   Datasets given together (two colors) were recorded together and get the
%   same delay. The delays are stored in data.info.fieldDelay.
    movies = data(1).info.movies;
    for d = 1:numel(data)                                  %back to the time in the movie
        if isfield(data(d).info,'fieldDelay')
            data(d) = shiftTime(data(d),movies,-data(d).info.fieldDelay);
        end
    end
    if isnumeric(p.fieldDelay)
        delay = p.fieldDelay(:)'.*ones(1,numel(movies));
    elseif strcmp(p.fieldDelay,'firstSeen')
        delay = arrayfun(@(m) min(arrayfun(@(d) min([inf; d.tracks.time(d.tracks.movie == m); d.immobile.time(d.immobile.movie == m)]),data)),movies);
    else
        delay = zeros(1,numel(movies));
        for m = 1:numel(movies)
            parts = arrayfun(@(d) d.tracks(d.tracks.movie == movies(m),{'z','time'}),data,'UniformOutput',false);
            [release,drop] = releaseTime(vertcat(parts{:}),p);
            if drop >= p.releaseMinDrop
                delay(m) = release-p.fieldOff;
            else
                warning('Movie %d: no clear release found, the field is assumed to start with the movie',movies(m));
            end
        end
    end
    fprintf('Field switched on at (s, per movie): %s\n',num2str(delay,'%.2f  '));
    for d = 1:numel(data)
        data(d) = shiftTime(data(d),movies,delay);
        data(d).info.fieldDelay = delay;
    end
end

function data = shiftTime(data,movies,delay)
    names = intersect({'tracks','immobile','ghosts'},fieldnames(data));
    for name = names(:)'
        [~,k] = ismember(data.(name{1}).movie,movies);
        data.(name{1}).time = data.(name{1}).time-reshape(delay(k),[],1);
    end
end

function [release,drop] = releaseTime(T,p)
    %best step in the share of particles that are near the interface
    T     = T(T.z > -3*p.trapHeight,:);
    edges = 0:0.1:max(T.time);
    share = histcounts(T.time(T.z > -p.trapHeight),edges)./max(histcounts(T.time,edges),1);
    t     = edges(1:end-1);
    use   = t >= p.fieldOff-1;
    share = share(use); t = t(use);
    [release,drop] = deal(p.fieldOff,0); best = inf;
    for i = 6:numel(t)-5
        if t(i) < p.fieldOff, continue, end
        before = share(1:i-1); after = share(i:end);
        misfit = sum((before-mean(before)).^2)+sum((after-mean(after)).^2);
        if misfit < best
            best = misfit; release = t(i); drop = mean(before)-mean(after);
        end
    end
end
