%======================================================================
%> @brief Assemble the vertex-to-cell connectivity of the mesh union.
%
%> For every vertex of the mesh union, find the cells that contain
%> the vertex and their reconstruction weights. The weights are the
%> normalized inverse squared distances between the vertex and the
%> cell centroids, so that the weighted vertex average of the cell
%> means favours the closer cells.
%>
%> @retval Nvcmax Maximum number of cells connecting to one vertex
%> @retval Nvc    Number of cells connecting to each vertex, Nv x 1
%> @retval VToK   Cell index of the cells connecting to each vertex,
%>                Nvcmax x Nv
%> @retval VToM   Mesh index of the cells connecting to each vertex,
%>                Nvcmax x Nv
%> @retval VToW   Reconstruction weight of each connecting cell,
%>                Nvcmax x Nv; each column sums to one
%>
%> \ingroup NdgLimiter
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ Nvcmax, Nvc, VToK, VToM, VToW ] = assembleVertexCellConnect( obj )
Nv = obj.Nv; % total number of vertex
Nvc = zeros(Nv, 1); % number of cells connecting to each vertex
for m = 1:obj.Nmesh
    for k = 1:obj.meshUnion(m).K
        v = obj.meshUnion(m).EToV(:, k); % get the vertex index
        Nvc(v) = Nvc(v) + 1;
    end
end
% get the max number of cells connecting to each vertex
Nvcmax = max(Nvc);

VToK = zeros(Nvcmax, Nv);
VToM = zeros(Nvcmax, Nv);
Nvc = zeros(Nv, 1);
for m = 1:obj.Nmesh
    for k = 1:obj.meshUnion(m).K
        v = obj.meshUnion(m).EToV(:, k); % get the vertex index
        ind = Nvc(v)+1 + (v-1)*Nvcmax;
        VToK(ind) = k;
        VToM(ind) = m;
        Nvc(v) = Nvc(v) + 1;
    end
end

VToW = zeros(Nvcmax, Nv);
for n = 1:Nv
    w = zeros(Nvc(n), 1);
    for m = 1:Nvc(n)
        cellId = VToK(m, n);
        meshId = VToM(m, n);
        xc = obj.meshUnion(meshId).xc(cellId);
        yc = obj.meshUnion(meshId).yc(cellId);
        w(m) = 1./( (obj.meshUnion(meshId).vx(n) - xc).^2 ...
            + (obj.meshUnion(meshId).vy(n) - yc).^2 );
    end
    VToW( 1:Nvc(n), n ) = w./sum(w);
end
end% func
