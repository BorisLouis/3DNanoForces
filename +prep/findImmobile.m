function sites = findImmobile(tracks,p)
%FINDIMMOBILE finds particles that sit at one place from the start of a movie.
%   A site is immobile when it is occupied within the first p.immobileStart
%   seconds in which particles are seen and in at least a fraction
%   p.immobilePresence of the movie. If p.immobileEnd > 0 the same
%   fraction is needed in the last p.immobileEnd seconds, so after the field
%   is switched off. Otherwise it was a trapped particle that was released.
%   This works on positions, so it does not matter if the trace is broken.
%   sites : table with movie, x, y, z (nm) and the fraction of time occupied
    bin   = p.immobileRadius*2/3;
    sites = table('Size',[0 5],'VariableTypes',repmat({'double'},1,5),...
        'VariableNames',{'movie','x','y','z','presence'});
    for m = unique(tracks.movie)'
        T      = tracks(tracks.movie == m,:);
        T.time = T.time-min(T.time);                      %from the first particle seen
        late   = T.time >= max(T.time)-p.immobileEnd;
        origin = min([T.x T.y]);
        idx    = floor(([T.x T.y]-origin)/bin)+1;
        block  = floor(T.time/p.immobileBlock)+1;
        sz     = [max(idx) max(block)];
        used   = accumarray([idx block],1,sz) > 0;
        used   = movmax(movmax(used,3,1),3,2);            %tolerate jitter over bin borders
        presence = mean(used,3);
        nStart   = ceil(p.immobileStart/p.immobileBlock);
        counts   = imgaussfilt(accumarray(idx,1,sz(1:2)),1);
        [ix,iy]  = find(imregionalmax(counts) & presence >= p.immobilePresence ...
                        & any(used(:,:,1:nStart),3));
        for i = 1:numel(ix)
            c = origin + ([ix(i) iy(i)]-0.5)*bin;
            for k = 1:3                                   %refine the center
                in = hypot(T.x-c(1),T.y-c(2)) < p.immobileRadius;
                c  = median([T.x(in) T.y(in)],1);
            end
            if ~any(in), continue, end
            presenceHere = numel(unique(block(in)))/sz(3);
            isNew = ~any(sites.movie == m & hypot(sites.x-c(1),sites.y-c(2)) < p.immobileRadius);
            stays = p.immobileEnd == 0 || numel(unique(block(in & late)))/numel(unique(block(late))) >= p.immobilePresence;
            if isNew && stays && presenceHere >= p.immobilePresence && min(T.time(in)) <= p.immobileStart
                sites(end+1,:) = {m,c(1),c(2),median(T.z(in)),presenceHere}; %#ok<AGROW>
            end
        end
    end
end
