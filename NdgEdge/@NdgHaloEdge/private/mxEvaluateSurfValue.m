%> @brief Gather the two trace values of every halo-edge face node
%> across the meshes of the union (pure-MATLAB fallback of the mex
%> extension).
%>
%> fM is gathered from the local mesh FToM(1) and fP from the
%> neighbouring mesh FToM(2) of each edge, which may differ per edge.
%>
%> \ingroup NdgEdge
function [ fM, fP ] = mxEvaluateSurfValue( FToM, FToE, FToN1, FToN2, fphys )
%MXEVALUATESURFVALUE Pure-MATLAB fallback of the mex extension.
%
% [fM, fP] = mxEvaluateSurfValue(FToM, FToE, FToN1, FToN2, fphys)
% gathers the two trace values of every face node of the halo edges
% from the per-mesh nodal fields in the cell array fphys: fM from the
% local mesh FToM(1) (element FToE(1) at its local nodes FToN1) and
% fP from the neighbouring mesh FToM(2) (element FToE(2) at FToN2).
% The compiled mex takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

Nfp = size( FToN1, 1 );
Ne = size( FToN1, 2 );

m1 = FToM( 1 ); % local mesh number (scalar, first slot)
e1 = FToE( 1, : );
e2 = FToE( 2, : );
m2 = FToM( 2, : ); % neighbouring mesh number of each edge

fphysM = fphys{ m1 };
Nfield = size( fphysM, 3 );
Np = size( fphysM, 1 );

lin1 = FToN1 + ( e1 - 1 )*Np;

fM = zeros( Nfp, Ne, Nfield );
fP = zeros( Nfp, Ne, Nfield );
for fld = 1:Nfield
    f = fphysM( :, :, fld );
    fM( :, :, fld ) = reshape( f( lin1 ), Nfp, Ne );
end
% exterior traces may come from different meshes
for k = 1:Ne
    f2 = fphys{ m2( k ) };
    Np2 = size( f2, 1 );
    lin2 = FToN2( :, k ) + ( e2( k ) - 1 )*Np2;
    for fld = 1:Nfield
        fpk = f2( :, :, fld );
        fP( :, k, fld ) = reshape( fpk( lin2 ), Nfp, 1 );
    end
end
end
