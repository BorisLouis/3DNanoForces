function formatAxes3D(ax,viewpoint)
%FORMATAXES3D labels (um), view and box of a 3D plot
    xlabel(ax,'X (\mum)'); ylabel(ax,'Y (\mum)'); zlabel(ax,'Z (\mum)');
    view(ax,viewpoint); box(ax,'on'); grid(ax,'on');
    if isequal(viewpoint,[0 90]), axis(ax,'image'); else, axis(ax,'tight'); end
end
