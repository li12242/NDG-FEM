%> @brief Assemble the mass matrix of the 2-D inner edge from the
%> standard line element.
%>
%> \ingroup NdgEdge
function obj = assembleMassMatrix( obj )

cell = StdLine( obj.mesh.cell.N );
obj.M = cell.M;
obj.Nfp = cell.Np;
obj.r = cell.r;

end