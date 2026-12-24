%> @brief Assemble the strong-form RHS of the halo (exterior boundary)
%> edges on the local side (pure-MATLAB fallback of the mex extension).
%>
%> The jump (fluxM - fluxS) is lifted through the face mass matrix Mb,
%> weighted by the face Jacobian Js and scattered back onto the face
%> nodes of the local element only.
%>
%> \ingroup NdgEdge
function frhs = mxEvaluateStrongFormEdgeRHS( invM, Mb, FToE, FToN1, ...
    Js, J, fluxM, fluxS )
%MXEVALUATESTRONGFORMEDGERHS Pure-MATLAB fallback of the mex extension.
%
% frhs = mxEvaluateStrongFormEdgeRHS(invM, Mb, FToE, FToN1, Js, J,
% fluxM, fluxS) assembles the strong-form edge contribution to the
% element RHS of the halo (exterior boundary) edges: the jump (fluxM -
% fluxS) is lifted through the face mass matrix Mb, weighted by the
% face Jacobian Js, scattered back to the face nodes of the local
% element and finally premultiplied by invM and divided by J. Only
% the local side is updated - the exterior side lives in another
% mesh. The compiled mex takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

[Np, K] = size( J );
Nfield = size( fluxM, 3 );
e1 = FToE( 1, : );
lin1 = FToN1 + ( e1 - 1 )*Np;

frhs = zeros( Np, K, Nfield );
for fld = 1:Nfield
    dfM = fluxM( :, :, fld ) - fluxS( :, :, fld );
    % face-lifted nodal increment of the local side of each edge
    RM = Mb*( Js.*dfM );
    % scatter-add onto the face nodes of the local elements
    rhs = accumarray( lin1(:), RM(:), [Np*K, 1] );
    rhs = reshape( rhs, Np, K );
    frhs( :, :, fld ) = invM*rhs./J;
end
end
