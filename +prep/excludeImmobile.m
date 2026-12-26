function data = excludeImmobile(data,p)
%EXCLUDEIMMOBILE moves traces that stay on an immobile site to data.immobile
%   Traces that arrive from elsewhere are kept, even if they stop moving.
    T     = data.tracks;
    sites = data.info.immobileSites;
    onSite = false(height(T),1);
    for i = 1:height(sites)
        onSite = onSite | (T.movie == sites.movie(i) & ...
            hypot(T.x-sites.x(i),T.y-sites.y(i)) < p.immobileRadius);
    end
    [~,~,id] = unique(T.trace);
    remove   = accumarray(id,onSite,[],@mean) >= p.immobileInside;
    data.immobile = T(remove(id),:);
    if p.immobileExclude
        data.tracks = T(~remove(id),:);
    end
end
