%> @brief Evaluate both traces on the halo side faces.
%>
%> Gathers fM and fP, the two trace values of every face node of the
%> halo side edges, from the nodal fields of the local and the
%> neighbouring meshes.
%>
%> \ingroup NdgEdge
function [ fM, fP ] = matEvaluateSurfValue( obj, fphys )

[ fM, fP ] = mxEvaluateSurfValue( obj.FToM, obj.FToE, obj.FToN1, obj.FToN2, fphys );
end

