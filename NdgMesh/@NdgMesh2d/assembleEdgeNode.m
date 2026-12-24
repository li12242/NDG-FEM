%> @brief Build and cache the edge-node connection used by the mesh-based (eidM/eidP) solvers.
%>
%> The layout is (TNfp x K): the rows of column k stack the face nodes
%> of element k face by face, mirroring the legacy 1d edge API.
%>
%> \ingroup NdgMesh
function [eidM, eidP, eidtype] = assembleEdgeNode( obj )
%ASSEMBLEEDGENODE Build and cache the edge-node connection used by the
% mesh-based (eidM/eidP) solvers, mirroring the 1d legacy API:
%   eidM    linear node index of the local (minus) side face node
%   eidP    linear node index of the adjacent (plus) side face node
%   eidtype boundary condition type of each face node
%
% The layout is (TNfp x K): the rows of column k stack the face nodes of
% element k face by face, matching mesh.cell.assembleNormalVector. The
% node matching (including the orientation of the adjacent face) is taken
% from the InnerEdge/BoundaryEdge objects.

if ~isempty( obj.eidM )
    eidM = obj.eidM;
    eidP = obj.eidP;
    eidtype = obj.eidtype;
    return;
end

cell = obj.cell;
Np = cell.Np;
TNfp = cell.TNfp;
eidM = zeros( TNfp, obj.K );
eidP = zeros( TNfp, obj.K );
eidtype = repmat( int8( enumBoundaryCondition.Inner ), TNfp, obj.K );

% start row of each face in the stacked layout
fstart = ones( cell.Nface, 1 );
for f = 2:cell.Nface
    fstart(f) = fstart(f-1) + cell.Nfp(f-1);
end

% interior faces: both sides are filled with the matched node indices
% NOTE the row layout must match mesh.cell.assembleNormalVector, i.e. the
% Fmask order of each face. The matching from the InnerEdge object
% (FToN1/FToN2) is row-aligned but its order is the edge node order, so
% the indices are permuted back to the Fmask order of each element.
edge = obj.InnerEdge;
for e = 1:edge.Ne
    k1 = edge.FToE(1, e); f1 = edge.FToF(1, e);
    k2 = edge.FToE(2, e); f2 = edge.FToF(2, e);
    r1 = fstart(f1):(fstart(f1)+edge.Nfp-1);
    r2 = fstart(f2):(fstart(f2)+edge.Nfp-1);
    n1 = edge.FToN1(:, e);   % local node ids of the k1 side (edge order)
    n2 = edge.FToN2(:, e);   % local node ids of the k2 side (edge order)
    fm1 = cell.Fmask(1:cell.Nfp(f1), f1);
    fm2 = cell.Fmask(1:cell.Nfp(f2), f2);
    [tf1, loc1] = ismember(fm1, n1);
    [tf2, loc2] = ismember(fm2, n2);
    assert( all(tf1) && all(tf2), 'assembleEdgeNode: unmatched face nodes' );
    eidM(r1, k1) = fm1 + (k1-1)*Np;
    eidP(r1, k1) = n2(loc1) + (k2-1)*Np;
    eidM(r2, k2) = fm2 + (k2-1)*Np;
    eidP(r2, k2) = n1(loc2) + (k1-1)*Np;
end

% boundary faces: the plus side falls back to the local node, and the
% face type is set by the halo edge. The node order is again the Fmask
% order of the local face.
edge = obj.BoundaryEdge;
for e = 1:edge.Ne
    k1 = edge.FToE(1, e); f1 = edge.FToF(1, e);
    r1 = fstart(f1):(fstart(f1)+edge.Nfp-1);
    fm1 = cell.Fmask(1:cell.Nfp(f1), f1);
    n1 = edge.FToN1(:, e);
    assert( all(ismember(fm1, n1)), 'assembleEdgeNode: unmatched boundary face nodes' );
    eidM(r1, k1) = fm1 + (k1-1)*Np;
    eidP(r1, k1) = eidM(r1, k1);
    eidtype(r1, k1) = int8( edge.ftype(e) );
end

obj.eidM = eidM;
obj.eidP = eidP;
obj.eidtype = eidtype;
end% func
