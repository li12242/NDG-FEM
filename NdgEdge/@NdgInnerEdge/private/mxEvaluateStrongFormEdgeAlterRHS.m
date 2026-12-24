%> @brief Assemble the strong-form edge RHS with the alternating flux
%> (pure-MATLAB fallback of the mex extension).
%>
%> The jumps (fluxM - fluxP) and (fluxP - fluxM) of both sides of every
%> inner edge are lifted through the face mass matrix Mb, weighted by the
%> face Jacobian Js and scattered back onto the face nodes of the two
%> adjacent elements.
%>
%> \ingroup NdgEdge
function frhs = mxEvaluateStrongFormEdgeAlterRHS( invM, Mb, FToE, FToN1, ...
    FToN2, Js, J, fluxM, fluxP )
%MXEVALUATESTRONGFORMEDGEALTERRHS Pure-MATLAB fallback of the mex
% extension.
%
% frhs = mxEvaluateStrongFormEdgeAlterRHS(invM, Mb, FToE, FToN1,
% FToN2, Js, J, fluxM, fluxP) assembles the strong-form edge
% contribution to the element RHS with the alternating flux form: the
% jumps (fluxM - fluxP) and (fluxP - fluxM) are lifted through the
% face mass matrix Mb, weighted by the face Jacobian Js, scattered
% back to the face nodes of both adjacent elements and finally
% premultiplied by invM and divided by J. The compiled mex takes
% precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

[Np, K] = size( J );
Nfield = size( fluxM, 3 );
e1 = FToE( 1, : );
e2 = FToE( 2, : );
lin1 = FToN1 + ( e1 - 1 )*Np;
lin2 = FToN2 + ( e2 - 1 )*Np;

frhs = zeros( Np, K, Nfield );
for fld = 1:Nfield
    dfM = fluxM( :, :, fld ) - fluxP( :, :, fld );
    dfP = fluxP( :, :, fld ) - fluxM( :, :, fld );
    % face-lifted nodal increments of both sides of each edge
    RM = Mb*( Js.*dfM );
    RP = -( Mb*( Js.*dfP ) );
    % scatter-add onto the face nodes of the two adjacent elements
    rhs = accumarray( lin1(:), RM(:), [Np*K, 1] ) ...
        + accumarray( lin2(:), RP(:), [Np*K, 1] );
    rhs = reshape( rhs, Np, K );
    frhs( :, :, fld ) = invM*rhs./J;
end
end
