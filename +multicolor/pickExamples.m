function traps = pickExamples(traps,data,p)
%PICKEXAMPLES the p.nExamples clearest traps of each kind: traps where
%particles were seen arriving first, then the longest trapping (or overlap)
    seen = false(height(traps),1); score = seen+0;
    for i = 1:height(traps)
        e1 = data(1).events(traps.events1{i},:); e2 = data(2).events(traps.events2{i},:);
        length1 = max([0; e1.tEnd-e1.tStart]); length2 = max([0; e2.tEnd-e2.tStart]);
        both     = ~isempty(e1) && ~isempty(e2);
        seen(i)  = (isempty(e1) || any(e1.arrival)) && (isempty(e2) || any(e2.arrival));
        if traps.kind(i) == "both together", score(i) = traps.overlap(i);
        elseif both,                         score(i) = min(length1,length2);
        else,                                score(i) = max(length1,length2);
        end
    end
    traps.arrivalSeen = seen; traps.score = score;
    traps = sortrows(traps,{'arrivalSeen','score'},'descend');
    keep  = [];
    for kind = ["only color 1","only color 2","both together","both in turn"]
        k    = find(traps.kind == kind);
        keep = [keep; k(1:min(p.nExamples,numel(k)))]; %#ok<AGROW>
    end
    traps = traps(keep,:);
end
