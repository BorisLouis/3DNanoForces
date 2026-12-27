function data = prepareColors(files,names,p)
%PREPARECOLORS preprocesses the two colors of one experiment and puts them
%in the same coordinates, without the particles of color 2 seen in channel 1
%   files : {file color 1, file color 2}, names : names used in the figures
    data = cellfun(@(f) prep.prepareTracks(f,p),files);
    [~,same] = ismember(data(2).info.movies,data(1).info.movies);
    assert(all(same) && numel(same) == numel(data(1).info.movies),'The two colors do not contain the same movies');
    for c = 1:2
        data(c).info.label = names{c};
    end
    data = multicolor.registerColors(data,p);
    data = prep.alignTime(multicolor.removeGhosts(data,p),p);
end
