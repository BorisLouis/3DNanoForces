function c = dataColors(n)
%DATACOLORS one color per dataset, magenta and green for two colors
    c = [0.80 0.10 0.60; 0.10 0.60 0.20; lines(max(n-2,0))];
    c = c(1:n,:);
end
