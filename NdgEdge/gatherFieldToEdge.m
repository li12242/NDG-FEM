%======================================================================
%> @brief Gather the nodal field of a mesh onto its edge nodes.
%
%> The mesh-based solvers store the physical field on the mesh nodes
%> with the layout Np x K [x Nfield], while the boundary data (the
%> exterior field of a Clamped boundary condition, the bottom
%> elevation of a 3d runup case, ...) lives on the edge nodes in the
%> edge order, with the layout Nfp x Ne [x Nfield]. This helper maps
%> the mesh layout onto the edge order of the owning side of every
%> edge, so that the gather does not have to be spelled out through
%> the FToN1/FToE index arithmetic at every call site.
%>
%>     val = gatherFieldToEdge( edge, fphys )
%>     val = gatherFieldToEdge( edge, fphys, fieldId )
%>
%> @param[in] edge   Edge object with the FToN1 and FToE properties
%>                   (any of the NdgInnerEdge and NdgBottomInnerEdge3d
%>                   families)
%> @param[in] fphys Nodal field of the owning mesh, Np x K [x Nfield]
%> @param[in] fieldId Optional index of a single field; when given,
%>                   the output drops the field dimension
%> @retval val      Field on the edge nodes of the owning side, in
%>                   the edge order: Nfp x Ne [x Nfield]
%>
%> \ingroup NdgEdge
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ val ] = gatherFieldToEdge( edge, fphys, fieldId )

Nfp = size( edge.FToN1, 1 );
Ne = size( edge.FToN1, 2 );
Np = size( fphys, 1 );
K = size( fphys, 2 );
Nfield = size( fphys, 3 );

if ( nargin < 3 )
    fieldId = 1:Nfield;
end

% linear (column-major) node indices of the owning side
lin = edge.FToN1 + ( edge.FToE(1, :) - 1 )*Np;

val = zeros( Nfp, Ne, numel(fieldId) );
for i = 1:numel( fieldId )
    fld = fieldId( i );
    if ( Nfield == 1 )
        f = fphys;
    else
        f = fphys( :, :, fld );
    end
    val( :, :, i ) = reshape( f( lin ), Nfp, Ne );
end
if ( numel( fieldId ) == 1 )
    val = val( :, :, 1 );
end
end% func
