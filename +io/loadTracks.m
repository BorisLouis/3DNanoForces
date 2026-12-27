function data = loadTracks(file,movies)
%LOADTRACKS loads a trackResults file and puts all localizations in one table.
%   data = io.loadTracks(file,movies)
%   movies : IDs of the movies to keep, [] keeps all
%   data.tracks : table with x,y,z (nm), frame, time (s), intensity,
%                 movie, trace.
%                 Sorted by trace, then by frame. The time is frame number x
%                 frame time, because the recorded time of single frames can be
%                 off by up to a second when the computer was busy.
%   data.info   : name, folder, movies, frameTime (s), fieldOfView (nm)
    S       = load(file,'trackRes');
    traces  = S.trackRes.traces;
    movieID = cell2mat(traces(:,2));
    if ~isempty(movies)
        traces  = traces(ismember(movieID,movies),:);
        movieID = cell2mat(traces(:,2));
    end
    assert(~isempty(traces),'No traces found in %s for the requested movies',file);

    nPoints = cellfun(@height,traces(:,1));
    all     = cellfun(@(t) [t.col t.row t.z t.t t.rT/1000 intensityOf(t)],traces(:,1),'UniformOutput',false);
    all     = vertcat(all{:});
    number  = repelem((1:numel(nPoints))',nPoints,1);
    data.tracks = array2table([all, movieID(number), number],...
        'VariableNames',{'x','y','z','frame','time','intensity','movie','trace'});
    data.tracks = sortrows(data.tracks,{'trace','frame'});

    [folder,name]         = fileparts(file);
    data.info.name        = name;
    data.info.label       = name;
    data.info.folder      = folder;
    data.info.movies      = unique(movieID)';
    data.info.frameTime   = median(diff(unique(data.tracks.time(data.tracks.movie == movieID(1)))));
    for m = data.info.movies
        in = data.tracks.movie == m; t = double(data.tracks.frame(in))*data.info.frameTime;
        data.tracks.time(in) = t+median(data.tracks.time(in)-t);
    end
    data.info.fieldOfView = [min(all(:,1:2)); max(all(:,1:2))]; %[xmin ymin; xmax ymax]
end

function v = intensityOf(t)
    v = NaN(height(t),1);
    if ismember('intensity',t.Properties.VariableNames), v = t.intensity; end
end
