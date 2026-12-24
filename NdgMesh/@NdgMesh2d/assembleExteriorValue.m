%======================================================================
%> @brief Assemble the boundary-edge values into the mesh face layout.
%
%> The boundary data (e.g. the external field of the Clamped boundary
%> condition) is stored on the boundary edge nodes in the edge order,
%> with the layout Nfp x Ne [x Nfield]. This method maps it onto the
%> mesh face-value layout TNfp x K [x Nfield] used by the mesh-based
%> (eidM/eidP) solvers. Only the faces of the given boundary
%> condition type are filled; all other entries are zero, so the
%> result can be scattered onto the surface trace with the eidtype
%> mask, e.g.
%>
%>     fe = mesh.assembleExteriorValue( fext, ...
%>              enumBoundaryCondition.Clamped );
%>     ind = ( mesh.eidtype == int8(enumBoundaryCondition.Clamped) );
%>     fp(ind) = fe(ind);
%>
%> The result preserves the number of field dimensions of the input:
%> a 2d input (Nfp x Ne) yields a 2d output (TNfp x K).
%>
%> @param[in] obj The NdgMesh2d object
%> @param[in] edgeVal Boundary values in the boundary-edge order,
%>                   Nfp x Ne [x Nfield]
%> @param[in] bcType Boundary condition type of the faces to fill
%> @retval val      Boundary values in the mesh face layout,
%>                  TNfp x K [x Nfield], zero except on those faces
%>
%> \ingroup NdgMesh
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ val ] = assembleExteriorValue( obj, edgeVal, bcType )
edge = obj.BoundaryEdge;
cell = obj.cell;
Nfield = size( edgeVal, 3 );
val = zeros( cell.TNfp, obj.K, Nfield );

% the running face-node index of each local face in the mesh layout
fstart = ones( cell.Nface, 1 );
for f = 2:cell.Nface
    fstart(f) = fstart(f-1) + cell.Nfp(f-1);
end
for e = 1:edge.Ne
    if edge.ftype(e) == bcType
        k1 = edge.FToE(1, e);
        f1 = edge.FToF(1, e);
        r1 = fstart(f1):(fstart(f1) + edge.Nfp - 1);
        % the edge nodes may be ordered differently from the Fmask
        % rows of this face; permute them back
        fm1 = cell.Fmask(1:cell.Nfp(f1), f1);
        [~, loc] = ismember( fm1, edge.FToN1(:, e) );
        val(r1, k1, :) = reshape( edgeVal(loc, e, :), [], Nfield );
    end
end
if ( Nfield == 1 )
    val = val(:,:,1);
end
end% func
