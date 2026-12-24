%> @brief Null viscosity solver.
%> 
%> Placeholder solver used when no viscosity is requested: its RHS
%> evaluation is a no-op, so the advection solver alone drives the
%> solution.
%> \ingroup NdgPhys
classdef NdgNonVisSolver < NdgAbstractVisSolver
    
    methods
        function obj = NdgNonVisSolver( phys )
            obj = obj@NdgAbstractVisSolver( phys, 0, 0 );
        end
        
        function matEvaluateRHS( obj, fphys, frhs )
        end% func
    end
    
end

