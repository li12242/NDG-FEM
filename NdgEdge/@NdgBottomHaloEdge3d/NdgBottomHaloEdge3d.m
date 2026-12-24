classdef NdgBottomHaloEdge3d < NdgBottomInnerEdge3d
    %NDGBOTTOMHALOEDGE3D Halo edge on the bottom surface of the 3-D mesh
    %   Detailed explanation goes here
    
    properties ( SetAccess = protected )
        %> edge type
        ftype
    end
    
    methods
        function obj = NdgBottomHaloEdge3d( meshUnion3d, meshId )
            obj = obj@NdgBottomInnerEdge3d( meshUnion3d, meshId );
        end
        
        [ frhs ] = matEvaluateStrongFormEdgeRHS( obj, fluxM, fluxS )
    end
    
    methods ( Access = protected )
        obj = assembleEdgeConnect( obj, mesh, mesh2d );
    end
    
end

