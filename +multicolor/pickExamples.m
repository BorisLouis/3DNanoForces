function traps = pickExamples(traps,bits,p)
%PICKEXAMPLES the p.nExamples clearest traps of each kind: the most
%arrivals that were tracked, then the longest sequence, then the longest overlap
    traps.row  = (1:height(traps))';                       %rows used in bits
    traps.seen = accumarray(bits.row,bits.seen,[height(traps) 1]);
    traps = sortrows(traps,{'seen','nBits','overlap'},'descend');
    keep  = [];
    for kind = ["only color 1","only color 2","both together","both in turn"]
        k    = find(traps.kind == kind);
        keep = [keep; k(1:min(p.nExamples,numel(k)))]; %#ok<AGROW>
    end
    traps = traps(keep,:);
end
