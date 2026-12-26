function label = quantityLabel(p)
%QUANTITYLABEL axis label of the quantity in p.quantity
    labels = struct('speed','Speed (\mum/s)','dragForce','Drag force (fN)','accForce','Acceleration force (fN)');
    label  = labels.(p.quantity);
end
