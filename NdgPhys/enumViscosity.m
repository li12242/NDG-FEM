%> @brief Enumeration of the viscosity (diffusion) schemes.
%> 
%> Selects between no viscosity and the LDG (local discontinuous
%> Galerkin) viscosity discretization.
%> \ingroup NdgPhys
classdef enumViscosity < int8
    
    enumeration
        None (0)
        LDG  (1)
    end
    
end

