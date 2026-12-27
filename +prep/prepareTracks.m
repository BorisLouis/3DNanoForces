function data = prepareTracks(file,p)
%PREPARETRACKS does all preprocessing of one dataset:
%   load, find immobile particles, align movies, reconnect traces and
%   exclude the immobile particles, and put t = 0 at field on.
%   The result is stored next to the figures and reused as long as neither
%   the data nor the preprocessing settings change.
%   data.tracks   : localizations used in the analysis
%   data.immobile : localizations of the excluded immobile particles
%   data.info     : dataset information, including the alignment
    [folder,name] = fileparts(char(file));
    source = dir(file);
    assert(~isempty(source),'File not found: %s',file);
    tag.info.folder = folder; tag.info.name = name;
    cache = [io.outputName(tag,'prepared',p) '.mat'];

    isPrep = startsWith(fieldnames(p),{'stitch','align','immobile','interface','movies'});
    names  = fieldnames(p);
    key    = jsonencode({'time from frames',rmfield(p,names(~isPrep)),source.bytes,source.datenum});
    if isfile(cache)
        S = load(cache);
        if isfield(S,'key') && strcmp(S.key,key)
            data = prep.alignTime(S.data,p);
            fprintf('%s: using the prepared tracks\n',name);
            return
        end
    end

    data  = io.loadTracks(char(file),p.movies);
    nRaw  = numel(unique(data.tracks.trace));
    data.info.immobileSites = prep.findImmobile(data.tracks,p);
    data  = prep.alignMovies(data,p);
    data.tracks = prep.stitchTraces(data.tracks,p);
    nStitched   = numel(unique(data.tracks.trace));
    data  = prep.excludeImmobile(data,p);
    data.info.nTraces = [nRaw nStitched numel(unique(data.tracks.trace))];
    fprintf('%s: %d traces, %d after reconnecting, %d after excluding immobile particles\n',...
        name,data.info.nTraces);
    save(cache,'data','key');
    data = prep.alignTime(data,p);
end
