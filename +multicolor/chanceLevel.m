function n = chanceLevel(data,p)
%CHANCELEVEL number of traps with both colors that is expected by chance
%   Color 2 is displaced by p.chanceShift nm in four directions, so that
%   real pairs are lost and only accidental ones remain.
%   n : [both together, both in turn], mean over the directions
    n = zeros(4,2);
    directions = p.chanceShift*[1 0; -1 0; 0 1; 0 -1];
    data(1).info.ghosts.leak = 0;                          %nothing leaks from a displaced particle
    data(1).ghosts = data(1).ghosts([],:);
    for i = 1:4
        moved = data;
        for name = {'events','tracks','immobile'}
            moved(2).(name{1}).x = data(2).(name{1}).x+directions(i,1);
            moved(2).(name{1}).y = data(2).(name{1}).y+directions(i,2);
        end
        moved(2).info.immobileSites.x = data(2).info.immobileSites.x+directions(i,1);
        moved(2).info.immobileSites.y = data(2).info.immobileSites.y+directions(i,2);
        traps  = multicolor.compareTraps(moved,p);
        n(i,:) = [sum(traps.kind == "both together") sum(traps.kind == "both in turn")];
    end
    n = mean(n,1);
end
