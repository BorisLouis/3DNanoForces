function [fig,tiles] = newFigure(rows,cols,p,panel)
%NEWFIGURE figure with a grid of panels, panel = [width height] in pixels
    if nargin < 4, panel = [560 480]; end
    visible = {'off','on'};
    fig     = figure('Color','w','Visible',visible{p.showFigures+1},...
        'Position',[40 40 min([cols rows].*panel,[1900 1300])]);
    tiles   = tiledlayout(fig,rows,cols,'TileSpacing','compact','Padding','compact');
end
