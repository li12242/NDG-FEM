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
edge = obj.InnerEdge;
for e = 1:edge.Ne
    k1 = edge.FToE(1, e); f1 = edge.FToF(1, e);
    k2 = edge.FToE(2, e); f2 = edge.FToF(2, e);
    r1 = fstart(f1):(fstart(f1)+edge.Nfp-1);
    r2 = fstart(f2):(fstart(f2)+edge.Nfp-1);
    eidM(r1, k1) = edge.FToN1(:, e) + (k1-1)*Np;
    eidP(r1, k1) = edge.FToN2(:, e) + (k2-1)*Np;
    eidM(r2, k2) = edge.FToN2(:, e) + (k2-1)*Np;
    eidP(r2, k2) = edge.FToN1(:, e) + (k1-1)*Np;
end

% boundary faces: the plus side falls back to the local node, and the
% face type is set by the halo edge
edge = obj.BoundaryEdge;
for e = 1:edge.Ne
    k1 = edge.FToE(1, e); f1 = edge.FToF(1, e);
    r1 = fstart(f1):(fstart(f1)+edge.Nfp-1);
    eidM(r1, k1) = edge.FToN1(:, e) + (k1-1)*Np;
    eidP(r1, k1) = eidM(r1, k1);
    eidtype(r1, k1) = int8( edge.ftype(e) );
end

obj.eidM = eidM;
obj.eidP = eidP;
obj.eidtype = eidtype;
end% func
