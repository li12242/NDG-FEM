%> @brief The 1d Barth-Jespersen limiter (not implemented).
%
%> The 1d Barth-Jespersen limiter has never been completed: it relies
%> on the cell extrema (accessCellExtrema) that is not available, and
%> calling matLimit would fail with a missing-method error. Fail with
%> an explicit message instead, so that the unsupported usage is
%> reported as such.
%>
%> \ingroup NdgLimiter
% ======================================================================
%> This class is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef NdgBJ1d < NdgBJAbstract
    
    methods
        function obj = NdgBJ1d( mesh )
            obj = obj@NdgBJAbstract( mesh );
        end
        
        function fphys = matLimit( obj, fphys, fldId )
            msgID = 'NdgBJ1d:NotImplemented';
            msgtext = ['The 1d Barth-Jespersen limiter is not ', ...
                'implemented; use the TVB limiter (NdgTVB1d) instead.'];
            throw( MException( msgID, msgtext ) );
        end% func
    end
    
end
