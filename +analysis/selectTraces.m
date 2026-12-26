function tracks = selectTraces(tracks,minFrames,timeWindow)
%SELECTTRACES keeps the localizations in timeWindow (s) of traces with at
%least minFrames localizations in that window
    if nargin > 2
        tracks = tracks(tracks.time >= timeWindow(1) & tracks.time <= timeWindow(2),:);
    end
    [first,last,number] = analysis.traceLimits(tracks.trace);
    nFrames = last-first+1;
    tracks  = tracks(nFrames(number) >= minFrames,:);
end
