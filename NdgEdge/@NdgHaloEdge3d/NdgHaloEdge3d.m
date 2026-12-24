%> @brief Halo edges on the vertical side boundary of the 3-D mesh
%> union.
%>
%> Extends NdgSideEdge3d to the exterior (ghost) faces shared with the
%> neighbouring meshes, storing the boundary face type and the
%> coordinates of the boundary nodes.
%>
%> \ingroup NdgEdge
classdef NdgHaloEdge3d < NdgSideEdge3d
    properties ( SetAccess = protected )
        %> face type of each edge
        ftype
        %> boundary coordinate
        xb, yb, zb
    end

    methods (Access = public)
        function obj = NdgHaloEdge3d( meshUnion3d, meshId )
            obj = obj@NdgSideEdge3d(meshUnion3d, meshId);
        end

        %> evaluate right-hand-side for surface integral term
        frhs = matEvaluateStrongFormEdgeRHS( obj, fluxM, fluxP, fluxS );
        %> get surface values from physical field
        [ fM, fP ] = matEvaluateSurfValue( obj, fphys );
    end
    
    methods ( Access = protected )
        obj = assembleEdgeConnect( obj, mesh );
        obj = assembleNodeProject( obj, mesh );
    end

end