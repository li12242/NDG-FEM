%> @brief Inner edge of the 1-D mesh union.
%>
%> Reuses the generic NdgInnerEdge assembly and only specializes the
%> 1-D mass matrix, edge connectivity and node projection.
%>
%> \ingroup NdgEdge
classdef NdgInnerEdge1d < NdgInnerEdge
    %NDGINNEREDGE1D Inner edge of the 1-D mesh union
    %   Detailed explanation goes here
    
    methods
        function obj = NdgInnerEdge1d( meshUnion, meshId )
            obj = obj@NdgInnerEdge( meshUnion, meshId );
        end
    end
    
    methods( Access = protected )
        obj = assembleMassMatrix( obj );
        %> connect edge to elements
        obj = assembleEdgeConnect( obj, mesh )
        obj = assembleNodeProject( obj, mesh )
    end
end

