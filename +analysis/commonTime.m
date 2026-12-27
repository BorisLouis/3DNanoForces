function [first,last] = commonTime(data)
%COMMONTIME time window that is recorded in every movie of every dataset
    [first,last] = deal(-inf,inf);
    for d = 1:numel(data)
        [~,~,m] = unique(data(d).tracks.movie);
        first = max([first; accumarray(m,data(d).tracks.time,[],@min)]);
        last  = min([last;  accumarray(m,data(d).tracks.time,[],@max)]);
    end
end
