%> @brief Enumeration of the temporal discretization methods.
%> 
%> Identifies the time integration scheme (Euler, RK45, RK22, RK33)
%> used to march the physical field in time.
%> \ingroup NdgPhys
classdef enumTemporalDiscrete < int8
    
    enumeration
        Euler   (1)
        RK45    (2)
        RK22    (3)
        RK33    (4)
    end
    
end
