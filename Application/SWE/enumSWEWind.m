%> @brief Wind forcing type enumeration for the SWE.
%>
%> Selects the none, wind-velocity or wind-stress forcing option.
%>
%> \ingroup SWE
classdef enumSWEWind < int8
    
    enumeration
        None   (1)
        UV     (2)
        Stress (3)
        %File  (4)
    end
    
end


