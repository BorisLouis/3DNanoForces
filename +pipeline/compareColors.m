function traps = compareColors(data,p)
%COMPARECOLORS finds traps with one or both colors, and saves the list, an
%overview and examples of each kind
    traps  = multicolor.compareTraps(data,p);
    chance = multicolor.chanceLevel(data,p);
    writetable(removevars(traps,{'events1','events2'}),[io.outputName(data,'traps_by_color',p) '.csv']);
    disp(groupsummary(traps,'kind'));
    fprintf('Expected by chance: %.1f both together, %.1f both in turn\n',chance);

    io.saveFigure(plots.overlayTraces(data,p),data,'traces3D_overlay',p);
    io.saveFigure(plots.trapKinds(data,traps,chance,p),data,'traps_by_color',p);
    examples = multicolor.pickExamples(traps,data,p);
    for kind = unique(examples.kind)'
        fig = plots.trapExamples(data,examples(examples.kind == kind,:),p);
        io.saveFigure(fig,data,['examples_' char(strrep(kind,' ','_'))],p);
    end
end
