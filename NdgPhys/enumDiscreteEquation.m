%> @brief Enumeration of the discrete equation forms.
%> 
%> Selects between the weak and the strong form of the discrete
%> governing equations.
%> \ingroup NdgPhys
classdef enumDiscreteEquation < int8
    
    enumeration
        Weak    (0)
        Strong  (1)
    end
    
end

