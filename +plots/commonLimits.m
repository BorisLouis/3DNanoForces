function limits = commonLimits(data,p)
%COMMONLIMITS XYZ range (nm) shared by all datasets, with p.zRange for z
    XY     = arrayfun(@(d) [min(d.tracks{:,{'x','y'}}); max(d.tracks{:,{'x','y'}})],data,'UniformOutput',false);
    XY     = vertcat(XY{:});
    limits = [min(XY) p.zRange(1); max(XY) p.zRange(2)-1];
end
