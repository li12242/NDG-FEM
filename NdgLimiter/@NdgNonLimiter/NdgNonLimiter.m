%> @brief The no-op limiter.
%>
%> The limiter leaves the physical fields unchanged, so it can be
%> used to disable limiting.
%>
%> \ingroup NdgLimiter
classdef NdgNonLimiter < NdgAbstractLimiter
    
    methods
        function obj = NdgNonLimiter( mesh )
            obj = obj@NdgAbstractLimiter( mesh );
        end
        
        function fphys = matLimit( obj, fphys, fieldId )
            % doing nothing
        end
    end
    
end

