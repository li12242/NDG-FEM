%======================================================================
%> @brief Impose the exterior values on the boundary faces of a type.
%
%> Replaces the face values with the exterior values on every
%> boundary face of the given boundary condition type, e.g. the
%> external field of the Clamped boundary condition:
%>
%>     fP = edge.imposeExteriorValue( fP, fext, ...
%>              enumBoundaryCondition.Clamped );
%
%> Both fP and fext are stored on the boundary edge nodes in the
%> edge order, with the layout Nfp x Ne [x Nfield].
%>
%> @param[in] obj The NdgHaloEdge object
%> @param[in] fP     Face values in the edge order, Nfp x Ne [x Nfield]
%> @param[in] fext   Exterior values in the edge order
%> @param[in] bcType Boundary condition type of the faces to replace
%> @retval fP        Face values with the exterior values imposed
%>
%> \ingroup NdgEdge
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ fP ] = imposeExteriorValue( obj, fP, fext, bcType )
ind = ( obj.ftype == bcType );
fP(:, ind) = fext(:, ind);
end% func
