function fig = controlConcentration(C,p)
%CONTROLCONCENTRATION concentration in each control movie
    [fig,tl] = plots.newFigure(1,1,p); ax = nexttile(tl);
    errorbar(ax,1:height(C),C.mean,C.std,'ok','MarkerFaceColor','k');
    xlim(ax,[0 height(C)+1]); xlabel(ax,'Control movie'); ylabel(ax,'Particles per 1000 \mum^3');
end
