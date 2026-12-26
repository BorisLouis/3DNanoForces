function B = binVectors(V,plane,bin,minCount)
%BINVECTORS averages vectors on a 2D grid
%   plane    : 'xy', 'xz', 'yz', or 'rz' (r is the distance to x = y = 0,
%              averaged over all directions)
%   bin      : [horizontal vertical] bin size (nm)
%   minCount : bins with fewer vectors are NaN
%   B.a, B.b : bin centers, B.u, B.v : mean components, B.count
    vectorOf = struct('x','u','y','v','z','w');
    if strcmp(plane,'rz')
        a  = hypot(V.x,V.y);
        ua = (V.x.*V.u+V.y.*V.v)./max(a,eps);              %radial component
    else
        a  = V.(plane(1)); ua = V.(vectorOf.(plane(1)));
    end
    b  = V.(plane(2)); ub = V.(vectorOf.(plane(2)));

    ea = floor(min(a)/bin(1))*bin(1):bin(1):max(a)+bin(1);
    eb = floor(min(b)/bin(2))*bin(2):bin(2):max(b)+bin(2);
    ia = discretize(a,ea); ib = discretize(b,eb);
    sz = [numel(eb)-1 numel(ea)-1];
    B.count = accumarray([ib ia],1,sz);
    B.u = accumarray([ib ia],ua,sz)./B.count;
    B.v = accumarray([ib ia],ub,sz)./B.count;
    B.u(B.count < minCount) = NaN;
    B.v(B.count < minCount) = NaN;
    B.a = ea(1:end-1)+bin(1)/2;
    B.b = eb(1:end-1)+bin(2)/2;
    B.plane = plane;
end
