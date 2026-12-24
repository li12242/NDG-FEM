%> @brief Assemble the strong-form RHS of the bottom inner edges
%> against a single-valued flux.
%>
%> \ingroup NdgEdge
function [ frhs ] = matEvaluateStrongFormEdgeRHS( obj, fluxM, fluxP, fluxS )

frhs = mxEvaluateStrongFormEdgeRHS( ...
    obj.mesh.cell.invM, obj.M, ...
    obj.FToE, obj.FToN1, obj.FToN2, ...
    obj.Js, obj.mesh.J, fluxM, fluxP, fluxS );

end
