function [at,node] = atTrap(x,y,array,radius)
%ATTRAP tells which positions are at a trap of the array, and at which one
%   At most radius(1) away along the first axis of the array and radius(2)
%   along the second (nm). node holds the two trap indices.
    uv   = ([x y]-array.origin)/array.vectors';
    node = round(uv);
    away = abs(uv-node).*vecnorm(array.vectors);
    at   = sum((away./radius).^2,2) <= 1;
end
