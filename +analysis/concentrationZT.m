function C = concentrationZT(tracks,info,binT,binZ,limitsZ,limitsT)
%CONCENTRATIONZT concentration as a function of height and time
%   C.map : particles per 1000 um^3 (nz x nt), averaged over the frames of a
%           time bin and over all movies
    C.z    = limitsZ(1):binZ:limitsZ(2);
    C.t    = binT*(ceil(limitsT(1)/binT):floor(limitsT(2)/binT)); %so that t = 0 is an edge
    counts = histcounts2(tracks.z,tracks.time,C.z,C.t);
    volume = prod(diff(info.fieldOfView))*binZ*1e-9/1000;    %in 1000 um^3
    C.map  = counts/(volume*numel(info.movies)*binT/info.frameTime);
end
