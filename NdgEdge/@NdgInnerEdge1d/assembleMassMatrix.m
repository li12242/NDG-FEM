%> @brief Assemble the mass matrix of the 1-D inner edge from the
%> standard point element.
%>
%> \ingroup NdgEdge
function obj = assembleMassMatrix( obj )
%ASSEMBLEMASSMATRIX Assemble the mass matrix of the 1-D inner edge
%   Detailed explanation goes here

cell = StdPoint( obj.mesh.cell.N );
obj.M = cell.M;
obj.Nfp = cell.Np;
obj.r = cell.r;

end

