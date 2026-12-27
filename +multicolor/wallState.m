function state = wallState(tracks,traps,bits,c,p)
%WALLSTATE state of every localization of color c
%   0 : not near the interface, 1 : near the interface but moving,
%   2 : in a trap, from the arrival to the loss (see multicolor.trapSequences)
    state = double(abs(tracks.z) <= p.trapHeight);
    for i = 1:height(traps)
        in = state == 1 & tracks.movie == traps.movie(i) & hypot(tracks.x-traps.x(i),tracks.y-traps.y(i)) <= p.trapRadius;
        n  = multicolor.countInTrap(bits(bits.row == i & bits.color == c,:),tracks.time(in));
        n(tracks.time(in) > p.fieldOff) = 0;
        in(in) = n > 0; state(in) = 2;
    end
end
