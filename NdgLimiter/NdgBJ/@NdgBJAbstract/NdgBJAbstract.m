%> @brief The abstract Barth-Jespersen limiter class.
%
%> The class assembles the vertex-to-cell connectivity and the edge
%> weights shared by the Barth-Jespersen limiters, and leaves the
%> limiter function itself (matLimit) to the concrete subclasses.
%>
%> \ingroup NdgLimiter
% ======================================================================
%> This class is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef NdgBJAbstract < NdgAbstractLimiter
    
    properties
        %> Number of vertices
        Nv
        %> number of cells connecting at each vertex
        Nvc
        %> maximum number of cells connecting at one vertex
        Nvcmax
        %> cell index containing each vertex
        VToK
        %> mesh index of cells containing each vertex
        VToM
        %> reconstruction weights of each cell connecting to the vertex
        VToW
        %> integral weights on the facial nodes
        ws
    end
    
    methods
        function obj = NdgBJAbstract( mesh )
            obj = obj@NdgAbstractLimiter( mesh );
            obj.Nv = max( [mesh.Nv] ); % the global vertex indices span every mesh
            [ obj.Nvcmax, obj.Nvc, obj.VToK, obj.VToM, obj.VToW ] = ...
                assembleVertexCellConnect( obj );
            obj.ws = assembleEdgeWeights( obj );
        end
    end
    
    methods( Abstract )
        %> \brief Integral weights on the facial nodes of each mesh
        ws = assembleEdgeWeights( obj )
    end
    
end
