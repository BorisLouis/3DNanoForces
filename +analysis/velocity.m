function V = velocity(tracks,p,radius)
%VELOCITY speed or force vectors between consecutive localizations
%   p.quantity : 'speed'     um/s
%                'dragForce' Stokes drag in fN, 6*pi*viscosity*radius*speed
%                'accForce'  mass x acceleration in fN. Brownian particles
%                            are overdamped, so this is mostly noise.
%   The measured times are used, so missing frames do not matter.
%   V : table with position (nm), vector u,v,w, magnitude, time, movie, trace
    M    = tracks{:,{'x','y','z','time'}};
    same = diff(tracks.trace) == 0;
    dt   = diff(M(:,4));
    vec  = diff(M(:,1:3))./dt*1e-3;                        %nm/s to um/s
    pos  = (M(1:end-1,1:3)+M(2:end,1:3))/2;
    time = (M(1:end-1,4)+M(2:end,4))/2;
    row  = (1:numel(dt))';
    switch p.quantity
        case 'speed'
        case 'dragForce'
            vec = 6*pi*p.viscosity*radius*vec*1e-6*1e15;
        case 'accForce'
            mass = 4/3*pi*radius^3*p.density;
            vec  = mass*diff(vec)*1e-6./diff(time)*1e15;
            pos  = M(2:end-1,1:3); time = M(2:end-1,4);
            same = same(1:end-1) & same(2:end); row = row(1:end-1);
        otherwise
            error('Unknown quantity: %s',p.quantity);
    end
    V = array2table([pos vec sqrt(sum(vec.^2,2)) time],'VariableNames',{'x','y','z','u','v','w','magnitude','time'});
    V.movie = tracks.movie(row);
    V.trace = tracks.trace(row);
    V = V(same,:);
end
