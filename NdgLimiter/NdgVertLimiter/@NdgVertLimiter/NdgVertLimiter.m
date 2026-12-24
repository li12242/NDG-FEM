classdef NdgVertLimiter < NdgAbstractLimiter
    
    properties( SetAccess = protected )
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
    end
    
    methods
        function obj = NdgVertLimiter( mesh )
            obj = obj@NdgAbstractLimiter( mesh );
            obj.Nv = max( [mesh.Nv] ); % the global vertex indices span every mesh
            [ obj.Nvcmax, obj.Nvc, obj.VToK, obj.VToM, obj.VToW ] = ...
                assembleVertexCellConnect( obj );
        end
    end
    
    methods( Abstract )
        fphys = matLimit( obj, fphys, fieldId );
    end
    
end

