function [t,label] = traceTime(tracks,mode)
%TRACETIME time used to color traces: 'relative' (0 to 1 within each trace),
%'elapsed' (s since the start of the trace) or 'movie' (s in the movie)
    [first,last,number] = analysis.traceLimits(tracks.trace);
    t0   = tracks.time(first(number));
    tEnd = tracks.time(last(number));
    switch mode
        case 'relative', t = (tracks.time-t0)./max(tEnd-t0,eps); label = 'Relative time in trace';
        case 'elapsed',  t = tracks.time-t0;  label = 'Time in trace (s)';
        case 'movie',    t = tracks.time;     label = 'Time (s)';
        otherwise, error('Unknown time color: %s',mode);
    end
end
