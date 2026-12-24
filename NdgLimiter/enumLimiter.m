%> @brief Enumeration of the available limiter types.
%>
%> The int8 codes identify the limiter (None, Vert, TVB, BJ) applied
%> to the physical fields.
%>
%> \ingroup NdgLimiter
classdef enumLimiter < int8
    
    enumeration
        None (0)
        Vert (1)
        TVB  (2)
        BJ   (3)
    end
    
end

