function C = centerOnTrap(tracks,events)
%CENTERONTRAP moves the traces of all events to one common trap
%   C : tracks of the trapped particles up to the end of their event, with x
%       and y relative to where they were trapped, and extra columns
%       sinceTrapped (s, negative before trapping) and event
    first = analysis.traceLimits(tracks.trace);
    none  = tracks([],:); none.sinceTrapped = zeros(0,1); none.event = zeros(0,1);
    parts = [{none}; cell(height(events),1)];              %keeps the columns without events
    for i = 1:height(events)
        e    = events(i,:);
        r    = first(find(first <= e.firstRow,1,'last')):e.lastRow;
        part = tracks(r,:);
        part.x = part.x-e.x;
        part.y = part.y-e.y;
        part.sinceTrapped = part.time-e.tStart;
        part.event        = repmat(i,height(part),1);
        parts{i+1} = part;
    end
    C = vertcat(parts{:});
end
