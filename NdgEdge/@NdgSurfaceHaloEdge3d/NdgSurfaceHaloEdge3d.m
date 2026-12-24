%> @brief Halo edge on the top surface of the 3-D mesh.
%>
%> Specializes the bottom halo edge assembly to the uppermost layer of
%> the vertical mesh, with the upper-surface boundary condition.
%>
%> \ingroup NdgEdge
classdef NdgSurfaceHaloEdge3d < NdgBottomHaloEdge3d
    %NDGSURFACEHALOEDGE3D Halo edge on the top surface of the 3-D mesh
    %   Detailed explanation goes here
    
    methods
        function obj = NdgSurfaceHaloEdge3d( meshUnion3d, meshId )
            obj = obj@NdgBottomHaloEdge3d( meshUnion3d, meshId );
        end
    end
    
    methods ( Access = protected )
        obj = assembleEdgeConnect( obj, mesh, mesh2d );
    end
    
end

