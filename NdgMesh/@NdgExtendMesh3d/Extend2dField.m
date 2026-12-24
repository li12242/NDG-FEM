%> @brief Extend a 2-D field onto the 3-D prismatic mesh by vertical replication.
%>
%> The 2-D nodal field is copied onto every vertical layer of the
%> extended mesh, giving a 3-D nodal field constant along z.
%>
%> \ingroup NdgMesh
function [ field3d ] = Extend2dField( obj, field2d )
%EXTEND2DFIELD Extend a 2-D field onto the 3-D prismatic mesh
%   Detailed explanation goes here

K2d = obj.mesh2d.K;
field3d = zeros( obj.cell.Np, obj.K );

sk = ( (1:K2d) - 1 ) * obj.Nz + 1;
for n = 1 : obj.Nz
    field3d( :, sk ) = repmat( field2d, obj.cell.Npz, 1 );
    sk = sk + 1;
end

end
