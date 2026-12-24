%> @brief Gather the two trace values of every inner-edge face node
%> (pure-MATLAB fallback of the mex extension).
%>
%> fM is gathered from the element FToE(1) at its local nodes FToN1
%> and fP from the element FToE(2) at FToN2 of the nodal field fphys.
%>
%> \ingroup NdgEdge
function [ fM, fP ] = mxEvaluateSurfValue( FToE, FToN1, FToN2, fphys )
%MXEVALUATESURFVALUE Pure-MATLAB fallback of the mex extension.
%
% [fM, fP] = mxEvaluateSurfValue(FToE, FToN1, FToN2, fphys) gathers
% the two trace values of every face node of the inner edges from the
% nodal field fphys (Np x K [x Nfield]): fM from the element FToE(1)
% at its local nodes FToN1, fP from the element FToE(2) at FToN2. The
% compiled mex takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

Nfp = size( FToN1, 1 );
Ne = size( FToN1, 2 );
Np = size( fphys, 1 );
Nfield = size( fphys, 3 );

e1 = FToE( 1, : );
e2 = FToE( 2, : );
% linear (column-major) indices of the face nodes in fphys
lin1 = FToN1 + ( e1 - 1 )*Np;
lin2 = FToN2 + ( e2 - 1 )*Np;

fM = zeros( Nfp, Ne, Nfield );
fP = zeros( Nfp, Ne, Nfield );
for fld = 1:Nfield
    f = fphys( :, :, fld );
    fM( :, :, fld ) = reshape( f( lin1 ), Nfp, Ne );
    fP( :, :, fld ) = reshape( f( lin2 ), Nfp, Ne );
end
end
