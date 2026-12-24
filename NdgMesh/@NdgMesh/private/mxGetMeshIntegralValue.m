%> @brief Pure-MATLAB fallback of the mesh integral mex extension.
%>
%> Returns the 1 x K row of the element integrals of a nodal field
%> (Np x K); the compiled mex takes precedence when it is available
%> (see the detailed comment below).
%>
%> \ingroup NdgMesh
function integralValue = mxGetMeshIntegralValue( nodeVal, wq, J, Vq )
%MXGETMESHINTEGRALVALUE Pure-MATLAB fallback of the mex extension.
%
% integralValue = mxGetMeshIntegralValue(nodeVal, wq, J, Vq) returns
% the 1 x K row of the element integrals of the nodal field nodeVal
% (Np x K): the field and the Jacobian are interpolated to the
% quadrature nodes (fq = Vq*f, Jq = Vq*J) and integrated with the
% quadrature weights (sum wq.*Jq.*fq). The compiled mex takes
% precedence when it is available; this file only runs on
% installations without the mex build.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

fq = Vq*nodeVal;
Jq = Vq*J;
integralValue = ( wq(:)' )*( Jq.*fq );
end
