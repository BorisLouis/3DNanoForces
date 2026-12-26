function tracks = stitchTraces(tracks,p)
%STITCHTRACES reconnects traces that were broken by missed detections.
%   The end of a trace is linked to the start of another one of the same
%   movie when at most p.stitchMissing frames are missing in between and
%   they are at most p.stitchDistance nm apart in 3D. Closest pairs are
%   linked first. With p.stitchUnambiguous, a link is only made if neither
%   trace has another candidate. Missing frames are not filled in.
    if p.stitchMissing < 1 || p.stitchDistance <= 0, return, end
    [first,last,number] = analysis.traceLimits(tracks.trace);
    M      = tracks{:,{'x','y','z','frame','movie'}};
    starts = M(first,:);
    ends   = M(last,:);

    links = zeros(0,3);                                    %[end start distance]
    for m = unique(ends(:,5))'
        inMovie = find(starts(:,5) == m);
        byFrame = accumarray(starts(inMovie,4),inMovie,[],@(x) {x});
        for e = find(ends(:,5) == m)'
            f    = ends(e,4) + (2:p.stitchMissing+1);      %+1 is the next frame: nothing missing
            cand = vertcat(byFrame{f(f <= numel(byFrame))});
            if isempty(cand), continue, end
            d    = sqrt(sum((starts(cand,1:3)-ends(e,1:3)).^2,2));
            ok   = d <= p.stitchDistance;
            links = [links; repmat(e,sum(ok),1) cand(ok) d(ok)]; %#ok<AGROW>
        end
    end
    if isempty(links), return, end

    if p.stitchUnambiguous
        nEnd   = accumarray(links(:,1),1);
        nStart = accumarray(links(:,2),1);
        links  = links(nEnd(links(:,1)) == 1 & nStart(links(:,2)) == 1,:);
    end
    links   = sortrows(links,3);
    [~,i]   = unique(links(:,1),'stable'); links = links(i,:);
    [~,i]   = unique(links(:,2),'stable'); links = links(i,:);

    newID    = conncomp(graph(links(:,1),links(:,2),[],numel(first)))';
    tracks.trace = newID(number);
    tracks   = sortrows(tracks,{'trace','frame'});
end
