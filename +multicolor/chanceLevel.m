function n = chanceLevel(data,p)
%CHANCELEVEL number of traps with both colors that is expected by chance
%   Color 2 is displaced by p.chanceShift nm in four directions, so that
%   real pairs are lost and only accidental ones remain.
%   n : [both together, both in turn], mean over the directions
    n = zeros(4,2);
    directions = p.chanceShift*[1 0; -1 0; 0 1; 0 -1];
    for i = 1:4
        moved = data;
        moved(2).events.x = data(2).events.x+directions(i,1);
        moved(2).events.y = data(2).events.y+directions(i,2);
        traps  = multicolor.compareTraps(moved,p);
        n(i,:) = [sum(traps.kind == "both together") sum(traps.kind == "both in turn")];
    end
    n = mean(n,1);
end
