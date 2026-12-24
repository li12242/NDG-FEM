%> @brief Limiter type enumeration for the SWE.
%>
%> Selects whether the slope limiter acts on the water depth or on
%> the free-surface elevation.
%>
%> \ingroup SWE
classdef enumSWELimiter < int8
    
    enumeration
        OnDepth     (1)
        OnElevation (2)
    end
    
end

