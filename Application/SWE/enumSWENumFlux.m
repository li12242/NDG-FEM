%> @brief Numerical flux type enumeration for the SWE.
%>
%> Selects the HLL, HLLC, Roe or Lax–Friedrichs approximate Riemann
%> flux used at element interfaces.
%>
%> \ingroup SWE
classdef enumSWENumFlux < int8
    
    enumeration
        HLL     (1)
        HLLC    (2)
        ROE     (3)
        LF      (4)
    end
end

