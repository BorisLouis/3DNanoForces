function [traps,bits] = compareColors(data,p)
%COMPARECOLORS finds which color is captured and which is not, the traps
%with one or both colors, and the order in which the particles arrive in
%each trap. Saves the lists, overviews and examples.
%   data needs the trapping events, see pipeline.trapping
    [traps,bits] = multicolor.compareTraps(data,p);
    chance = multicolor.chanceLevel(data,p);
    writetable(traps,[io.outputName(data,'traps_by_color',p) '.csv']);
    writetable(bits,[io.outputName(data,'trap_sequences',p) '.csv']);
    disp(groupsummary(traps,'kind')); disp(sortrows(groupcounts(traps,'sequence'),'GroupCount','descend'));
    fprintf('Expected by chance: %.1f both together, %.1f both in turn\n',chance);

    io.saveFigure(plots.wallConcentration(data,traps,bits,p),data,'interface_concentration',p);
    io.saveFigure(plots.overlayTraces(data,p),data,'traces3D_overlay',p);
    io.saveFigure(plots.trapKinds(data,traps,chance,p),data,'traps_by_color',p);
    io.saveFigure(plots.bitSummary(data,traps,bits,p),data,'bits_summary',p);
    examples = multicolor.pickExamples(traps,bits,p);
    for kind = unique(examples.kind)'
        shown = examples(examples.kind == kind,:); name = char(strrep(kind,' ','_'));
        io.saveFigure(plots.trapExamples(data,shown,p),data,['examples_' name],p);
        shown = shown(shown.nBits >= 2,:);
        if ~isempty(shown), io.saveFigure(plots.bitExamples(data,shown,bits,p),data,['bits_' name],p); end
    end
end
