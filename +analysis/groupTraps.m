function [events,traps] = groupTraps(events,p,array)
%GROUPTRAPS gives all events at the same place the same trap number
%   With an array these are the traps of the array. Otherwise events of one
%   trap are at most 2 x p.trapRadius apart.
%   traps : table with the center and number of events of each trap
    if nargin > 2 && ~isempty(array) && height(events) > 0
        [~,node] = analysis.atTrap(events.x,events.y,array,p.arrayRadius);
        [~,~,events.trap] = unique(node,'rows');
    elseif height(events) < 2
        events.trap = ones(height(events),1);
    else
        events.trap = clusterdata([events.x events.y],'Linkage','complete',...
            'Criterion','distance','Cutoff',2*p.trapRadius);
    end
    n     = accumarray(events.trap,1);
    traps = table((1:numel(n))',accumarray(events.trap,events.x)./n,accumarray(events.trap,events.y)./n,n,...
        'VariableNames',{'trap','x','y','events'});
end
