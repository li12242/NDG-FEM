%> @brief Water-depth limiter of the 1-D SWE.
%>
%> The apply method limits the water depth and the discharge hu
%> directly through the underlying slope limiter.
%>
%> \ingroup SWE
classdef SWEDepthLimiter1d
    %SWEDEPTHLIMITER1D Limit the water depth and discharge of the 1-D SWE
    %   Detailed explanation goes here
    
    methods
        function fphys = apply( obj, phys, fphys )
            fphys = phys.limiter.matLimit( fphys, 1 );
            fphys = phys.limiter.matLimit( fphys, 2 );
        end
    end
    
end

