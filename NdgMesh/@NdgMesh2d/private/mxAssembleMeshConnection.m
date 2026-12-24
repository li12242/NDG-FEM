%> @brief Pure-MATLAB fallback of the mesh connection mex extension.
%>
%> Connects the still-free faces of mesh 1 to the faces of mesh 2 that
%> share the same pair of global vertices; the compiled mex takes
%> precedence when it is available (see the detailed comment below).
%>
%> \ingroup NdgMesh
function [ EToM, EToE, EToF ] = mxAssembleMeshConnection( ...
    MeshId1, MeshId2, K1, K2, Nface1, Nface2, FToV1, FToV2, ...
    EToV1, EToV2, EToM, EToE, EToF )
%MXASSEMBLEMESHCONNECTION Pure-MATLAB fallback of the mex extension.
%
% [EToM, EToE, EToF] = mxAssembleMeshConnection(...) connects the
% still-free faces of mesh 1 to the faces of mesh 2 that share the
% same pair of global vertices. The connections assembled so far are
% inherited, so iterating over every neighbouring mesh merges the
% connections of a union of more than two meshes. A face is free
% only if EToE == its own element AND EToM == its own mesh id (the
% element numbers of the other meshes may coincide with its own
% number). The compiled mex takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

% inherit the connections assembled so far
EToM = EToM;
EToE = EToE;
EToF = EToF;

% vertex pair of every face of every element, column-major (f, k)
va1 = min( EToV1( FToV1(1, :)', : ), EToV1( FToV1(2, :)', : ) );
vb1 = max( EToV1( FToV1(1, :)', : ), EToV1( FToV1(2, :)', : ) );
va2 = min( EToV2( FToV2(1, :)', : ), EToV2( FToV2(2, :)', : ) );
vb2 = max( EToV2( FToV2(1, :)', : ), EToV2( FToV2(2, :)', : ) );

% match every face of mesh 1 against the faces of mesh 2
[tf, idx] = ismember( [va1(:), vb1(:)], [va2(:), vb2(:)], 'rows' );
idx = double( idx );

% decode the linear face index of mesh 2 into (k2, f2), both 1-based
k2 = ceil( idx/Nface2 );
k2( idx == 0 ) = 0;
f2 = idx - ( k2 - 1 )*Nface2;

% the still-free faces: attached to their own element and own mesh
kper = repmat( (1:K1), Nface1, 1 ); % own element of each (f, k) slot
free = ( EToE(:) == kper(:) ) & ( EToM(:) == MeshId1 );

% apply the matches to the free faces only
sel = free & tf;
EToM( sel ) = MeshId2;
EToE( sel ) = k2( sel );
EToF( sel ) = f2( sel );
end
