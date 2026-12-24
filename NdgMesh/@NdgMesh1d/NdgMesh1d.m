%> @brief One-dimensional mesh object built from line cells.
%>
%> The mesh assembles the boundary condition type of each face, the
%> legacy edge-node connection (eidM/eidP) and the outward normal
%> vector on the facial nodes at construction time.
%>
%> \ingroup NdgMesh
classdef NdgMesh1d < NdgMesh
    %NDGMESH1D 1-D mesh with line cells
    %   Detailed explanation goes here
    
    properties(Constant)
        type = enumMeshDim.One
    end
    
    properties( SetAccess = protected )
        %> boundary condition type of each face
        EToB    int8
        %> node index of minus/plus side on each face (legacy 1d edge API)
        eidM
        eidP
        eidtype
        %> outward normal vector on each facial node
        nx
        %> handle of the plotted figure
        figureHandle
    end
    
    methods(Hidden, Access = protected)
        function [ edge ] = makeConnectNdgEdge( obj, mesh1, mid0, mid1 )
            edge = NdgEdge1d( obj, mesh1, mid0, mid1 );
        end
        
        function obj = assembleJacobiFactor( obj )
            xr = obj.cell.Dr * obj.x;
            obj.J = xr; 
            obj.rx = 1./obj.J;
        end
    end% methods
    
    methods
        %> construction function
        function obj = NdgMesh1d( cell, Nv, vx, K, EToV, EToR, BCToV )
            if ( nargin < 7 )
                BCToV = zeros(2, 0);
            end
            vy = zeros(size(vx)); % vy is all zeros
            vz = zeros(size(vx)); % vz is all zeros
            obj = obj@NdgMesh(cell, Nv, vx, vy, vz, K, EToV, EToR );
            
            % assemble the boundary condition type of each face
            obj.EToB = assembleCellBoundary1d( obj, BCToV );
            % assemble the facial node connection (legacy 1d edge API)
            [ obj.eidM, obj.eidP, obj.eidtype ] = assembleEdgeNode1d( obj );
            % assemble the outward normal vector on facial nodes
            obj.nx = cell.assembleNormalVector( obj.x, obj.y, obj.z );
        end% func
        
        % assemble mesh connection
        function ConnectMeshUnion( obj, meshId, meshUnion )
            %> For a standalone mesh every neighbouring element belongs
            %> to the same (its own) mesh. This also fills EToM, which
            %> the mesh-union consumers (e.g. the TVB limiter) rely on;
            %> it stayed empty when this stub was left blank.
            obj.EToM = ones( obj.cell.Nface, obj.K ) * meshId;
        end
    end
    
end

function EToB = assembleCellBoundary1d( obj, BCToV )
% Assign the boundary condition type for each boundary face. The
% boundary vertex and its type are given in BCToV as
%   BCToV = [v1, v2, ...; bcType1, bcType2, ...]
% Faces without neighbours that are not listed in BCToV default to a
% zero-gradient (no-flux) boundary.
Nface = obj.cell.Nface;
EToB = repmat( int8( enumBoundaryCondition.Inner ), Nface, obj.K );
for k = 1:obj.K
    for f = 1:Nface
        if ( obj.EToE(f, k) ~= k )
            continue; % inner face
        end
        vert = obj.EToV( obj.cell.FToV(1, f), k );
        b = find( BCToV(1, :) == vert );
        if ( any(b) )
            EToB(f, k) = int8( BCToV(2, b(1)) );
        else
            EToB(f, k) = int8( enumBoundaryCondition.ZeroGrad );
        end
    end
end
end% func

function [eidM, eidP, eidtype] = assembleEdgeNode1d( obj )
% Build the legacy edge-node connection used by the 1d solvers:
%   eidM    linear node index of the local (minus) side node
%   eidP    linear node index of the adjacent (plus) side node
%   eidtype boundary condition type of each face
TNfp = obj.cell.TNfp;
Np = obj.cell.Np;
eidM = zeros( TNfp, obj.K );
eidP = zeros( TNfp, obj.K );
eidtype = repmat( int8( enumBoundaryCondition.Inner ), TNfp, obj.K );
for k1 = 1:obj.K
    eidM(:, k1) = (k1-1)*Np + obj.cell.Fmask(:);
    for f1 = 1:obj.cell.Nface
        k2 = obj.EToE(f1, k1);
        f2 = obj.EToF(f1, k1);
        eidP(f1, k1) = (k2-1)*Np + obj.cell.Fmask(1, f2);
        eidtype(f1, k1) = obj.EToB(f1, k1);
    end
end
end% func
