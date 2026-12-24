%> @brief Enumeration of the discrete volume integral types.
%> 
%> Selects between the Gauss quadrature and the quadrature-free
%> discretization of the volume integral.
%> \ingroup NdgPhys
classdef enumDiscreteIntegral < int8
    
    enumeration
        GaussQuadrature (0)
        QuadratureFree (1)
    end
    
end
