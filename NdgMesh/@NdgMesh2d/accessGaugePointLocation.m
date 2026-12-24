%> @brief Locate the cell containing each gauge point and build its nodal interpolation row.
%>
%> For the n-th gauge point the returned cellId(n) is the index of the
%> containing cell and Vg(n, :) is the nodal interpolation row, i.e. the
%> field value at the gauge point is Vg(n, :) * fphys(:, cellId(n), fld).
%> Gauge points outside of the mesh domain return cellId(n) = 0 and a
%> zero row in Vg. The local reference coordinates are obtained by
%> inverting the geometric map of the containing cell.
%>
%> \ingroup NdgMesh
function [ cellId, Vg ] = accessGaugePointLocation( obj, xg, yg, zg )

% locate the cell that contains each gauge point and build the nodal
% interpolation matrix at the local reference coordinates.
%
%   [ cellId, Vg ] = accessGaugePointLocation( obj, xg, yg, zg )
%
% For the n-th gauge point the returned cellId(n) is the index of the
% cell that contains it and Vg(n, :) is the nodal interpolation row,
% i.e. the field value at the gauge point is
%   Vg(n, :) * fphys(:, cellId(n), fld).
% Gauge points outside of the mesh domain return cellId(n) = 0 and a
% zero row in Vg.
%
% The local coordinates (r, s) are obtained by inverting the geometric
% map of the containing cell (see StdQuad/project_vert2node and
% StdTri/project_vert2node):
%   quadrilateral - bilinear map, inverted with Newton iteration;
%   triangle      - affine map, inverted with a direct linear solve.

xg = xg(:);
yg = yg(:);
Ng = numel( xg );
K = obj.K;
% number of vertices of each element (obj.Nv is the total vertex
% number of the whole mesh)
Nv = obj.cell.Nv;

vx = obj.vx( obj.EToV ); % vertex coordinate of each cell, Nv x K
vy = obj.vy( obj.EToV );

cellId = zeros( Ng, 1 );
rd = zeros( Ng, 1 );
sd = zeros( Ng, 1 );

for n = 1:Ng
    % point-in-cell test for all cells at once; a point lies inside a
    % convex cell if all edge cross products have the same sign
    gvx = vx - xg(n);
    gvy = vy - yg(n);
    cross = zeros( Nv, K );
    for f1 = 1:Nv
        f2 = mod( f1, Nv ) + 1;
        cross( f1, : ) = gvx( f1, : ) .* gvy( f2, : ) ...
            - gvx( f2, : ) .* gvy( f1, : );
    end
    ind = max( cross, [], 1 ) .* min( cross, [], 1 );
    k = find( ind >= 0, 1 );
    if isempty( k )
        continue; % gauge point outside of the mesh domain
    end
    cellId( n ) = k;
    xk = vx( :, k );
    yk = vy( :, k );

    if ( Nv == 3 )
        % triangle: the geometric map is affine
        A = 0.5 * [ xk(2) - xk(1), xk(3) - xk(1); ...
            yk(2) - yk(1), yk(3) - yk(1) ];
        b = [ xg(n) - 0.5*( xk(2) + xk(3) ); ...
            yg(n) - 0.5*( yk(2) + yk(3) ) ];
        rs = A \ b;
        rd( n ) = rs( 1 );
        sd( n ) = rs( 2 );
    else
        % quadrilateral: invert the bilinear map with Newton iteration
        r = 0;
        s = 0;
        for it = 1:10
            x = 0.25*( (1 - r)*(1 - s)*xk(1) + (1 + r)*(1 - s)*xk(2) ...
                + (1 + r)*(1 + s)*xk(3) + (1 - r)*(1 + s)*xk(4) );
            y = 0.25*( (1 - r)*(1 - s)*yk(1) + (1 + r)*(1 - s)*yk(2) ...
                + (1 + r)*(1 + s)*yk(3) + (1 - r)*(1 + s)*yk(4) );
            dxdr = 0.25*( -(1 - s)*xk(1) + (1 - s)*xk(2) ...
                + (1 + s)*xk(3) - (1 + s)*xk(4) );
            dxds = 0.25*( -(1 - r)*xk(1) - (1 + r)*xk(2) ...
                + (1 + r)*xk(3) + (1 - r)*xk(4) );
            dydr = 0.25*( -(1 - s)*yk(1) + (1 - s)*yk(2) ...
                + (1 + s)*yk(3) - (1 + s)*yk(4) );
            dyds = 0.25*( -(1 - r)*yk(1) - (1 + r)*yk(2) ...
                + (1 + r)*yk(3) + (1 - r)*yk(4) );
            delta = -[ dxdr, dxds; dydr, dyds ] \ [ x - xg(n); y - yg(n) ];
            r = r + delta( 1 );
            s = s + delta( 2 );
            if ( abs( delta(1) ) + abs( delta(2) ) ) < 1e-12
                break;
            end
        end
        rd( n ) = r;
        sd( n ) = s;
    end
end

% evaluate the orthogonal basis at the gauge points and convert the
% result to the nodal interpolation matrix
Np = obj.cell.Np;
Vg = zeros( Ng, Np );
for j = 1:Np
    Vg( :, j ) = obj.cell.orthogonal_func( obj.cell.N, j, rd, sd, 0 );
end
Vg = Vg / obj.cell.V;

% zero the rows of the points outside of the mesh domain
Vg( cellId == 0, : ) = 0;

end% func
