function mask = trapMask(tracks,p)
%TRAPMASK finds the areas where particles accumulate at the interface while
%the field is on
%   A pixel belongs to a trap when its density is p.maskFactor times the
%   median density of the occupied pixels.
%   mask.image : logical image, with the bin edges in mask.x and mask.y
    near   = abs(tracks.z) <= p.trapHeight & tracks.time >= p.fieldOn & tracks.time <= p.fieldOff;
    T      = tracks(near,:);
    mask.x = min(tracks.x):p.maskBin:max(tracks.x)+p.maskBin;
    mask.y = min(tracks.y):p.maskBin:max(tracks.y)+p.maskBin;
    density    = imgaussfilt(histcounts2(T.y,T.x,mask.y,mask.x),1);
    background = median(density(density > 0));
    mask.image = bwareaopen(density > p.maskFactor*background,p.maskMinArea);
    mask.density = density;
end
