function n = countInTrap(bits,time)
%COUNTINTRAP number of particles in a trap at the given times
%   bits : the rows of one trap and one color, see multicolor.trapSequences
    n = zeros(size(time));
    for k = 1:height(bits), n(time >= bits.time(k)) = bits.number(k); end
end
