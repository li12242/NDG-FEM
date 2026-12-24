%======================================================================
%> @brief Evaluate the vertex averages of the cell means.
%
%> For every vertex of the mesh union, evaluate
%>   fvert - the weighted average of the cell means connecting to
%>            the vertex (see assembleVertexCellConnect),
%>   fvmin - the minimum of the cell means connecting to the vertex,
%>   fvmax - the maximum of the cell means connecting to the vertex.
%>
%> @retval fvert  Weighted vertex average, Nv x 1
%> @retval fvmin  Minimum cell mean at each vertex, Nv x 1
%> @retval fvmax  Maximum cell mean at each vertex, Nv x 1
%> @retval cvar   Cell mean of each mesh, Nmesh x 1 cell of K x 1
%>
%> \ingroup NdgLimiter
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ fvert, fvmin, fvmax, cvar ] = matEvaluateVertAverage( obj, fphys, fieldId )
% calculate the cell averages
cvar = cell( obj.Nmesh, 1 );
for m = 1:obj.Nmesh
    cvar{m} = obj.meshUnion(m).GetMeshAverageValue( ...
        fphys{m}(:,:,fieldId) );
end

[ fvert, fvmin, fvmax ] = mxEvaluateVertAverage( cvar, obj.Nv, ...
    obj.Nvc, obj.VToM, obj.VToK, obj.VToW );
end% func
