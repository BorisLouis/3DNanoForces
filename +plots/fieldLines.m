function fieldLines(ax,p)
%FIELDLINES marks when the field is switched on, changed (p.phases) and off
%   (without entry in the legend)
    for x = [p.fieldOn p.phases(2:end-1) p.fieldOff]
        arrayfun(@(a) xline(a,x,'--','Color',[0.5 0.5 0.5],'HandleVisibility','off'),ax);
    end
end
