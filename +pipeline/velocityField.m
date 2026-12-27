function data = velocityField(data,p)
%VELOCITYFIELD calculates speed or force vectors and saves their figures.
%   Adds data.vectors, and data.approach (vectors of particles on their way
%   to a trap, relative to that trap) when the trapping events are known.
    radius = p.particleRadius.*ones(1,numel(data));
    planes = p.fieldPlanes;
    known  = isfield(data,'events');
    window = p.fieldWindow; if isempty(window), window = [p.fieldOn p.fieldOff]; end
    if known, planes = [planes {'rz'}]; end
    for d = 1:numel(data)
        T = analysis.selectTraces(data(d).tracks,p.traceMinFrames,window);
        data(d).vectors = analysis.rotateXY(analysis.velocity(T,p,radius(d)),p.fieldAngle);
        if known
            C = analysis.centerOnTrap(data(d).tracks,data(d).events(data(d).events.arrival,:));
            C = C(C.sinceTrapped <= 0,:); C.trace = C.event;
            data(d).approach = analysis.velocity(C,p,radius(d));
        end
    end
    io.saveFigure(plots.vectorField(data,p),data,[p.quantity '_vectors3D'],p);
    io.saveFigure(plots.vectorMaps(data,planes,p),data,[p.quantity '_maps'],p);
    io.saveFigure(plots.speedStatistics(data,p),data,[p.quantity '_distribution'],p);
end
