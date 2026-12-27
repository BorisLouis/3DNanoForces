function array = findTrapArray(events,p)
%FINDTRAPARRAY finds the regular array of traps from where particles stop
%   Looks for the array, with a spacing close to p.arrayPitch and a small
%   tilt, that has most events close to a trap. Particles that stop on a line
%   between the traps hardly count, because few of them are close to a trap.
%   events : from analysis.findTrapEvents without an array. The events of at
%            least p.arrayDwell seconds are used, or all if these are few.
%   array  : struct with origin (nm), vectors (nm, columns are the two axes)
%            and inside, the fraction of the used events that is at a trap.
%            Empty if there are fewer than p.arrayMinEvents events.
    long = events.tEnd-events.tStart >= p.arrayDwell;
    if sum(long) >= p.arrayMinEvents, events = events(long,:); end
    array = [];
    if height(events) < p.arrayMinEvents, return, end
    points = [events.x events.y]; middle = mean(points,1); points = points-middle;
    width  = mean(p.arrayRadius)/2;
    span   = max(max(points)-min(points));
    dPitch = width*min(p.arrayPitch)/span;
    pitch  = @(k) p.arrayPitch(k)*(1-p.arrayPitchRange):dPitch:p.arrayPitch(k)*(1+p.arrayPitchRange);
    best   = -inf;
    for tilt = -p.arrayMaxTilt:width/span/2:p.arrayMaxTilt
        turned = points*[cos(tilt) -sin(tilt);sin(tilt) cos(tilt)];
        for px = pitch(1)
            for py = pitch(2)                              %all origins at once: fold on one trap
                n = ceil([px py]/(width/2));
                H = accumarray(min(floor(mod(turned./[px py],1).*n)+1,n),1,n);
                [found,k] = max(reshape(imgaussfilt(H,1.5,'Padding','circular'),[],1));
                if found > best
                    [i,j] = ind2sub(n,k); best = found; q = [([i j]-0.5)./n.*[px py] px py tilt];
                end
            end
        end
    end
    q = fminsearch(@(q) -nearTraps(points,q,width),q);
    R = [cos(q(5)) -sin(q(5));sin(q(5)) cos(q(5))];
    array.origin  = middle+q(1:2)*R';
    array.vectors = R.*q(3:4);
    array.inside  = mean(analysis.atTrap(events.x,events.y,array,p.arrayRadius));
end

function s = nearTraps(points,q,width)
    turned = points*[cos(q(5)) -sin(q(5));sin(q(5)) cos(q(5))]-q(1:2);
    d2     = sum((turned-round(turned./q(3:4)).*q(3:4)).^2,2);
    s      = mean(exp(-d2/2/width^2));
end
