%> @brief Connect the still-free faces of this mesh to the neighbouring meshes of a union.
%>
%> The connection routine iterates over every neighbouring mesh and
%> inherits the previously assembled EToM/EToE/EToF, so unions of more
%> than two meshes are merged; only the still-free faces are matched.
%>
%> \ingroup NdgMesh
function ConnectMeshUnion( obj, meshId, meshUnion )

obj.ind = meshId;
obj.EToM = ones( obj.cell.Nface, obj.K ) * meshId;
for m = 1 : numel( meshUnion )
    if m == meshId
        continue; % jump this cycle
    end

    mesh1 = meshUnion(m);
    %> The connection routine inherits the previously assembled
    %> EToM/EToE/EToF, so iterating over every neighbouring mesh
    %> merges the connections (unions of more than two meshes are
    %> supported); only the still-free faces are matched.
    [ obj.EToM, obj.EToE, obj.EToF ] = mxAssembleMeshConnection( obj.ind, m, ...
        obj.K, mesh1.K, obj.cell.Nface, mesh1.cell.Nface, ...
        obj.cell.FToV, mesh1.cell.FToV, ...
        obj.EToV, mesh1.EToV, obj.EToM, obj.EToE, obj.EToF);
end

end% func