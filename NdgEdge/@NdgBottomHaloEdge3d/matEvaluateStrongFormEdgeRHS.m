%> @brief Assemble the strong-form RHS of the bottom halo edges
%> against a single-valued flux.
%>
%> Only the local side of every halo edge is updated; the exterior side
%> lives in the neighbouring mesh.
%>
%> \ingroup NdgEdge
function [ frhs ] = matEvaluateStrongFormEdgeRHS( obj, fluxM, fluxS )

frhs = mxEvaluateStrongFormEdgeRHS( ...
    obj.mesh.cell.invM, obj.M, ...
    obj.FToE, obj.FToN1, ...
    obj.Js, obj.mesh.J, fluxM, fluxS );
end

