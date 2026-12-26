function [shift,score,ok] = estimateShift(ref,mov,refSites,movSites,method,p)
%ESTIMATESHIFT XY shift (nm) to add to mov so that it matches ref.
%   score : correlation of the density maps after the shift ('pattern') or
%           number of matched particles ('immobile')
%   ok    : false when there is no clear match, the shift is then 0
    shift = [0 0]; score = NaN; ok = true;
    switch method
        case 'none'
        case 'firstFrames'
            early = @(T) T(T.frame <= p.alignFrames,:);
            a = early(ref); b = early(mov);
            shift = [mean(a.x)-mean(b.x), mean(a.y)-mean(b.y)];
        case 'immobile'
            D = pdist2(refSites{:,{'x','y'}},movSites{:,{'x','y'}});
            [d,j] = min(D,[],2);
            near  = d <= min(p.alignMaxShift,p.immobileRadius*2);
            score = sum(near);
            ok    = score >= p.alignMinSites;
            if ok
                shift = median(refSites{near,{'x','y'}}-movSites{j(near),{'x','y'}},1);
            end
        case 'pattern'
            lo    = min([ref.x ref.y; mov.x mov.y])-p.alignMaxShift;
            sz    = ceil((max([ref.x ref.y; mov.x mov.y])+p.alignMaxShift-lo)/p.alignBin)+1;
            a     = densityMap(ref,lo,sz,p.alignBin);
            b     = densityMap(mov,lo,sz,p.alignBin);
            C     = fftshift(real(ifft2(fft2(a).*conj(fft2(b)))))/sqrt(sum(a(:).^2)*sum(b(:).^2));
            center = floor(sz/2)+1;
            r      = floor(p.alignMaxShift/p.alignBin);
            C      = C(center(1)+(-r:r),center(2)+(-r:r)); %only allowed shifts
            [score,i] = max(C(:));
            [ix,iy]   = ind2sub(size(C),i);
            ok = score >= p.alignMinScore && all([ix iy] > 1) && all([ix iy] < size(C));
            if ok
                shift = ([ix iy]-r-1 + [peakOffset(C(ix+(-1:1),iy)) peakOffset(C(ix,iy+(-1:1)))])*p.alignBin;
            end
        otherwise
            error('Unknown alignment method: %s',method);
    end
end

function map = densityMap(T,lo,sz,bin)
    %the logarithm keeps a few very bright spots from dominating
    map = accumarray(floor(([T.x T.y]-lo)/bin)+1,1,sz);
    map = imgaussfilt(log1p(map),1);
    map = map - imgaussfilt(map,10);                      %remove uneven background
end

function d = peakOffset(v)
    %position of the maximum of a parabola through three points
    d = (v(1)-v(3))/(2*(v(1)-2*v(2)+v(3)));
end
