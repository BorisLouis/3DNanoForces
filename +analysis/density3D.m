function H = density3D(tracks,binXY,binZ,limits)
%DENSITY3D counts localizations in 3D bins
%   limits   : [xmin ymin zmin; xmax ymax zmax] (nm), taken from the data if
%              it is not given
%   H.counts : ny x nx x nz, with the bin edges in H.x, H.y and H.z
    XYZ = tracks{:,{'x','y','z'}};
    if nargin < 4, limits = [min(XYZ); max(XYZ)]; end
    bins  = [binXY binXY binZ];
    edges = arrayfun(@(i) limits(1,i):bins(i):limits(2,i)+bins(i),1:3,'UniformOutput',false);
    idx   = cell2mat(arrayfun(@(i) discretize(XYZ(:,i),edges{i}),1:3,'UniformOutput',false));
    idx   = idx(all(~isnan(idx),2),:);
    n     = cellfun(@numel,edges)-1;
    H.counts = accumarray(idx(:,[2 1 3]),1,n([2 1 3]));
    [H.x,H.y,H.z] = edges{:};
end
