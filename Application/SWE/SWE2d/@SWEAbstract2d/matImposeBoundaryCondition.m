%> @brief Impose the boundary condition on the 2-D surface values.
%>
%> Applies the external boundary data to the outer face values and
%> then performs the hydrostatic reconstruction of the inner and
%> outer face values.
%>
%> \ingroup SWE
function [ fM, fP ] = matImposeBoundaryCondition( obj, edge, nx, ny, fM, fP, fext )

% impose boundary condition
[ fP ] = mxImposeBoundaryCondition( obj.gra, nx, ny, fP, fext, int8( edge.ftype ) );

% hydrostatic reconstruction
[ fM, fP ] = mxHydrostaticReconstruction( obj.hmin, fM, fP );

end

