function names = labels(data)
%LABELS names of the datasets for legends
    names = arrayfun(@(d) d.info.label,data,'UniformOutput',false);
end
