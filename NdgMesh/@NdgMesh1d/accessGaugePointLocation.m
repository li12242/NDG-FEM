%> @brief Locate the element containing each gauge point and build its nodal interpolation row.
%>
%> For the n-th gauge point the returned cellId(n) is the index of the
%> element that contains it and Vg(n, :) is the nodal interpolation row.
%> Gauge points outside of the mesh domain return cellId(n) = 0 and a
%> zero row in Vg.
%>
%> \ingroup NdgMesh
function [ cellId, Vg ] = accessGaugePointLocation( obj, xg, yg, zg )

Ng = numel( xg );
xb = obj.x([1, end], :);
rd = zeros( Ng, 1 );
cellId = zeros( Ng, 1 );
for n = 1:Ng
    dx = xb - xg(n);
    id = find( dx(1,:).*dx(2,:) <= 0, 1 );
    if isempty( id )
        % the gauge point locates out of the mesh domain
        cellId(n) = 0;
        continue;
    end
    cellId(n) = id;
    rd(n) = ( xg(n) - obj.x(1, id) )./( obj.x(2, id) - obj.x(1, id) )*obj.cell.LAV - 1;
end

Vg = zeros(Ng, obj.cell.Np);
for n = 1:obj.cell.Np
    Vg(:, n) = obj.cell.orthogonal_func(obj.cell.N, n, rd, 0, 0);
end
Vg = Vg/obj.cell.V;

% zero the rows of the points outside of the mesh domain
Vg( cellId == 0, : ) = 0;

end

