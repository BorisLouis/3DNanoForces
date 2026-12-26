function coloredTraces(ax,tracks,color,lineWidth)
%COLOREDTRACES draws all traces in 3D (um). color is one value per
%localization (color coding) or an RGB triplet (one color for all).
    if isempty(tracks), return, end
    [first,~,number] = analysis.traceLimits(tracks.trace);
    row = NaN(height(tracks)+numel(first),1);              %one NaN after each trace
    row((1:height(tracks))'+number-1) = 1:height(tracks);
    x = pick(tracks.x,row)/1000; y = pick(tracks.y,row)/1000; z = pick(tracks.z,row)/1000;
    if isrow(color) && numel(color) == 3
        plot3(ax,x,y,z,'Color',color,'LineWidth',lineWidth);
    else
        c = pick(color,row);
        surface(ax,[x x],[y y],[z z],[c c],'FaceColor','none','EdgeColor','interp','LineWidth',lineWidth);
    end
end

function out = pick(v,row)
    out     = NaN(size(row));
    ok      = ~isnan(row);
    out(ok) = v(row(ok));
end
