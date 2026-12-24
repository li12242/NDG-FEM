function [ fext ] = getExactFunction( obj, time )
theta = obj.theta;
fext = cell( obj.Nmesh, 1 );

for m = 1:obj.Nmesh
    fext{m} = zeros(obj.meshUnion(m).cell.Np, obj.meshUnion(m).K, obj.Nfield);
    xc = obj.damPosition;
    yc = 0;
    dx = obj.meshUnion(m).x - xc;
    dy = obj.meshUnion(m).y - yc;
    x1d = xc + ( cos(-theta) * dx - sin(-theta) * dy );
    [ h, u ] = getExactDamBreak1d( obj.gra, obj.h0, obj.h1, ...
        obj.damPosition, x1d, time );
    hu = h.*u;
    fext{m}(:,:,1) = h;
    fext{m}(:,:,2) = cos(obj.theta) * hu;
    fext{m}(:,:,3) = sin(obj.theta) * hu;
end

end
