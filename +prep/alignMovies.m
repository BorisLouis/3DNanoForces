function data = alignMovies(data,p)
%ALIGNMOVIES puts all movies in the coordinates of the first one, with z = 0
%at the interface.
%   p.alignXY : 'pattern'     match the density maps of the movies
%               'immobile'    match the immobile particles
%               'firstFrames' match the mean position in the first frames
%               'none'
%   p.alignZ  : 'immobile'    interface at the median height of the immobile
%                             particles (uses 'interface' if there are too few)
%               'interface'   interface at the peak of the z histogram
%               'firstFrames' mean height of the first frames
%               'none'
%   The shifts are stored in data.info.alignment.
    T      = data.tracks;
    sites  = data.info.immobileSites;
    movies = data.info.movies;
    A      = table(movies','VariableNames',{'movie'});
    for i = 1:numel(movies)
        in = T.movie == movies(i);
        [A.shiftX(i),A.shiftY(i),A.score(i),A.aligned(i)] = deal(0,0,1,true);
        if i > 1
            ref = T.movie == movies(1);
            [s,A.score(i),A.aligned(i)] = prep.estimateShift(T(ref,:),T(in,:),...
                sites(sites.movie == movies(1),:),sites(sites.movie == movies(i),:),p.alignXY,p);
            A.shiftX(i) = s(1); A.shiftY(i) = s(2);
            if ~A.aligned(i)
                warning('%s: movie %d has no clear XY match and is not shifted',data.info.name,movies(i));
            end
        end
        [A.interfaceZ(i),A.methodZ{i}] = prep.findInterface(T(in,:),sites(sites.movie == movies(i),:),p);
    end

    [~,k]   = ismember(T.movie,A.movie);
    data.tracks.x = T.x + A.shiftX(k);
    data.tracks.y = T.y + A.shiftY(k);
    data.tracks.z = T.z - A.interfaceZ(k);
    [~,k]   = ismember(sites.movie,A.movie);
    sites.x = sites.x + A.shiftX(k);
    sites.y = sites.y + A.shiftY(k);
    sites.z = sites.z - A.interfaceZ(k);
    data.info.immobileSites = sites;
    data.info.alignment     = A;
    disp(A)
end
