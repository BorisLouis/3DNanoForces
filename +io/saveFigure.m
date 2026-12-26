function saveFigure(fig,data,plotType,p)
%SAVEFIGURE saves a figure next to the data as <dataset>_<plotType>.png (and .fig)
%   data : dataset or array of datasets shown in the figure
    outName = io.outputName(data,plotType,p);
    set(fig,'Color','w');
    exportgraphics(fig,[outName '.png'],'Resolution',p.resolution);
    if p.saveFig
        set(fig,'CreateFcn','set(gcbo,''Visible'',''on'')'); %visible when reopened
        savefig(fig,[outName '.fig']);
    end
    if ~p.showFigures
        close(fig);
    end
end
