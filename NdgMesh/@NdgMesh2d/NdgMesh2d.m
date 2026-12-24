%> @brief Two-dimensional mesh object for a single type of 2-D elements.
%>
%> The mesh contains only one type of elements (triangle or
%> quadrilateral) and provides several input methods to create the
%> object; the edge-node connection and the drawing caches are filled
%> on demand.
%>
%> \ingroup NdgMesh
%> Create the 2d mesh object. The object is inherited from the mesh
%> object and has special treatment for the 2d elements (triangle and
%> quadrilateral). The mesh object contains only one type of elements,
%> and allocate multiple choices to create the object. The input
%> methods include
classdef NdgMesh2d < NdgMesh
    properties( Constant )
        type = enumMeshDim.Two
    end
    
    %> edge-node connection used by the mesh-based (eidM/eidP) solvers,
    %> filled on demand by assembleEdgeNode
    properties ( SetAccess = protected, Hidden )
        eidM, eidP, eidtype
    end
    
    %> handle of the drawn surface and the cached sub-element
    %> triangulation used by draw
    properties ( SetAccess = protected, Hidden )
        figureHandle
        drawTri
    end
    
    methods( Hidden, Access = protected )
        
        function obj = assembleJacobiFactor(obj)
            Np = obj.cell.Np;
            K = obj.K;
            
            xr = obj.cell.Dr * obj.x;
            xs = obj.cell.Ds * obj.x;
            yr = obj.cell.Dr * obj.y;
            ys = obj.cell.Ds * obj.y;
            J = -xs .* yr + xr .* ys;
            
            obj.rx = ys ./ J; obj.sx = - yr ./ J;
            obj.ry =-xs ./ J; obj.sy =  xr ./ J;
            
            obj.J = J;
            obj.tx = zeros(Np, K);
            obj.ty = zeros(Np, K);
            obj.rz = zeros(Np, K);
            obj.sz = zeros(Np, K);
            obj.tz = zeros(Np, K);
        end
    end% methods
    
    % public methods
    methods( Access = public )
        function obj = NdgMesh2d(cell, Nv, vx, vy, K, EToV, EToR)
            [ EToV ] = makeCounterclockwiseVertexOrder( EToV, vx, vy );
            vz = zeros( Nv, 1 ); % vz is all zeros
            obj = obj@NdgMesh(cell, Nv, vx, vy, vz, K, EToV, EToR);
        end% func
        
        % assemble mesh connection
        ConnectMeshUnion( obj, meshId, meshUnion )
        % assemble the boundary-edge values into the mesh face layout
        val = assembleExteriorValue( obj, edgeVal, bcType )
    end% methods
    
    methods( Static )
        % assemble the edge structures of a mesh union in one call
        meshes = assembleUnion( meshes, BCToV, mode )
    end% methods
end