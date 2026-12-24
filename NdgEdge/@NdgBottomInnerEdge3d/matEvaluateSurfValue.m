%> @brief Evaluate both traces on the bottom inner faces.
%>
%> Gathers fM and fP, the two trace values of every face node of the
%> bottom inner edges, from the nodal field of the owning mesh.
%>
%> \ingroup NdgEdge
function [ fM, fP ] = matEvaluateSurfValue( obj, fphys )
%MATEVALUATESURFVALUE Evaluate both traces on the bottom inner faces
%   Detailed explanation goes here

m = obj.FToM;
[ fM, fP ] = mxEvaluateSurfValue( obj.FToE, obj.FToN1, obj.FToN2, fphys{m}  );
end

