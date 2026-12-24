%> @brief Make a uniform 1-D mesh on an interval.
%>
%> The interval is split into K elements with the given boundary
%> condition types.
%> \ingroup MeshUtility

function [ mesh ] = makeUniformMesh1d( N, xlim, K, bcType )

Nv = K + 1;
vx = linspace( xlim(1), xlim(2), Nv )';
EToV = [ 1:(Nv - 1); 2:Nv ]; 
EToR = enumRegion.Normal * ones( K, 1, 'int8' );

stdcell = StdLine( N );
% boundary vertices and their boundary condition types
BCToV = [1, Nv; double( bcType(1) ), double( bcType(2) )];
mesh = NdgMesh1d(stdcell, Nv, vx, K, EToV, EToR, BCToV);
% every neighbour belongs to this single mesh; this also fills EToM
mesh.ConnectMeshUnion( 1, mesh );
end

