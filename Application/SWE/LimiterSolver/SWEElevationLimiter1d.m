%> @brief Surface-elevation limiter of the 1-D SWE.
%>
%> The surface elevation is limited first and the water depth is
%> backed out from it, then the discharge hu is limited.
%>
%> \ingroup SWE
classdef SWEElevationLimiter1d
    %SWEELEVATIONLIMITER1D Limit the surface elevation and back out the depth
    %   Detailed explanation goes here
    
    methods
        
        function [ fphys ] = apply(obj, phys, fphys)
            for m = 1:phys.Nmesh % update new elevation
                fphys{m}(:,:,4) = fphys{m}(:,:,1) + fphys{m}(:,:,3);
            end
            fphys = phys.limiter.matLimit( fphys, 4 ); % enforce the elevation
            for m = 1:phys.Nmesh % update new elevation
                fphys{m}(:,:,1) = fphys{m}(:,:,4) - fphys{m}(:,:,3);
            end
            fphys = phys.limiter.matLimit( fphys, 2 );
        end
        
    end
    
end

