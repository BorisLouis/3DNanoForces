function [z,method] = findInterface(tracks,sites,p)
%FINDINTERFACE height (nm) of the interface in one movie, see prep.alignMovies
    method = p.alignZ;
    inside = @(z) z >= p.interfaceRange(1) & z <= p.interfaceRange(2);
    if strcmp(method,'immobile')
        z = median(sites.z(inside(sites.z)));
        if sum(inside(sites.z)) >= p.alignMinSites, return, end
        method = 'interface';
    end
    switch method
        case 'interface'
            edges  = p.interfaceRange(1):p.interfaceBin:p.interfaceRange(2);
            counts = smoothdata(histcounts(tracks.z,edges),'gaussian',5);
            [~,i]  = max(counts);
            z      = edges(i)+p.interfaceBin/2;
        case 'firstFrames'
            z = mean(tracks.z(tracks.frame <= p.alignFrames));
        case 'none'
            z = 0;
        otherwise
            error('Unknown alignment method: %s',method);
    end
end
