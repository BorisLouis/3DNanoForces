function T = rotateXY(T,angle)
%ROTATEXY rotates positions, and vectors if present, by angle (degrees)
%around the z axis, for instance to look along tilted electrodes
    if angle == 0, return, end
    R = [cosd(angle) -sind(angle); sind(angle) cosd(angle)];
    T{:,{'x','y'}} = T{:,{'x','y'}}*R';
    if ismember('u',T.Properties.VariableNames)
        T{:,{'u','v'}} = T{:,{'u','v'}}*R';
    end
end
