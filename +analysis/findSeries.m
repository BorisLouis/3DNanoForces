function series = findSeries(sets)
%FINDSERIES groups datasets of one session in which only one thing changes
%   series : struct array with rows (in sets), variable ('voltage' or
%            'frequency') and name
    series = struct('rows',{},'variable',{},'name',{});
    names  = {'voltage','frequency'};
    for v = 1:2
        group = findgroups(sets.session,sets.diameter,sets.(names{3-v}));
        for g = 1:max(group)
            rows = find(group == g);
            if numel(unique(sets.(names{v})(rows))) < 2, continue, end
            [~,o] = sort(sets.(names{v})(rows)); s = sets(rows(1),:);
            if v == 1, fixed = plots.frequencyLabel(s.frequency); else, fixed = sprintf('%g V',s.voltage); end
            series(end+1) = struct('rows',rows(o),'variable',names{v},...
                'name',sprintf('%g nm, %s',s.diameter,fixed)); %#ok<AGROW>
        end
    end
end
