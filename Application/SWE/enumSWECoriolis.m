%> @brief Coriolis force type enumeration for the SWE.
%>
%> Selects the none, beta-plane or latitude-dependent Coriolis option.
%>
%> \ingroup SWE
classdef enumSWECoriolis < int8
    
    enumeration
        None        (0)
        Beta        (1)
        Latitude    (2)
    end
    
end

