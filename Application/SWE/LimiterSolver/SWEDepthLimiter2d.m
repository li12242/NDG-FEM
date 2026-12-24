%> @brief Water-depth limiter of the 2-D SWE.
%>
%> The apply method limits the water depth and the two discharges hu
%> and hv directly through the underlying slope limiter.
%>
%> \ingroup SWE
classdef SWEDepthLimiter2d < handle
    
    methods
        
        function fphys = apply( obj, phys, fphys )
            fphys = phys.limiter.matLimit( fphys, 1 );
            fphys = phys.limiter.matLimit( fphys, 2 );
            fphys = phys.limiter.matLimit( fphys, 3 );
        end
    end% methods
    
end

