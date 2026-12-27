function traps = pickExamples(traps,bits,p)
%PICKEXAMPLES the p.nExamples clearest traps of each kind: those
%that stored several particles first, then the most arrivals that were
%tracked, the longest sequence and the longest overlap
    traps.row  = (1:height(traps))';                       %rows used in bits
    traps.seen = accumarray(bits.row,bits.seen & bits.change > 0,[height(traps) 1]);
    traps.multi = traps.nBits > 1;
    traps = sortrows(traps,{'multi','seen','nBits','overlap'},'descend');
    keep  = [];
    for kind = ["only color 1","only color 2","both together","both in turn"]
        k    = find(traps.kind == kind);
        keep = [keep; k(1:min(p.nExamples,numel(k)))]; %#ok<AGROW>
    end
    traps = traps(keep,:);
end
