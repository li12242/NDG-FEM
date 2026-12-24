%> @brief Integrate a 3-D field from the bottom up to every vertical node layer.
%>
%> For each node layer of the extended mesh the returned field is the
%> vertical integral of the input field from the bottom up to that
%> layer, so the top layer carries the full column integral.
%>
%> \ingroup NdgMesh
function [ fint3d ] = VerticalIntegralField( obj, field3d )
%VERTICALINTEGRALFIELD Integrate a 3-D field from the bottom up to each node
%   Detailed explanation goes here

Np2 = obj.mesh2d.cell.Np;
topNodeId = (obj.cell.Np - Np2 + 1):obj.cell.Np;
fint3d = zeros( obj.cell.Np, obj.K );
fmod = obj.cell.V \ (obj.Jz .* field3d);

sk = ( (1:obj.mesh2d.K) - 1 ) * obj.Nz + obj.Nz;
% bottom layer
fint3d(:, sk) = obj.cell.Vint * fmod(:, sk);
cellTopField = repmat( fint3d(topNodeId, sk), obj.cell.Npz, 1 );
for n = 2:obj.Nz
    sk = sk - 1;
    % upper layer   bottom layer
    fint3d(:, sk) = cellTopField + obj.cell.Vint * fmod( :, sk );
    cellTopField = repmat( fint3d(topNodeId, sk), obj.cell.Npz, 1 );
end

end

