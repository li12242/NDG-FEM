%> @brief Bottom friction type enumeration for the SWE.
%>
%> Selects the none, linear, quadratic or Manning friction option.
%>
%> \ingroup SWE
classdef enumSWEFriction < int8
    
    enumeration
        None   (1)
        Linear (2)
        Quadric (4)
        Manning (3)
    end
    
end


