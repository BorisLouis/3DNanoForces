function [first,last,number] = traceLimits(trace)
%TRACELIMITS first and last row of each trace in a table sorted by trace,
%and for each row the number (1,2,...) of the trace it is in
    if isempty(trace), [first,last,number] = deal(zeros(0,1)); return, end
    isNew  = [true; diff(trace) ~= 0];
    first  = find(isNew);
    last   = [first(2:end)-1; numel(trace)];
    number = cumsum(isNew);
end
