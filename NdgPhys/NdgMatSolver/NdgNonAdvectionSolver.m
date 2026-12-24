%> @brief Null advection solver.
%> 
%> Placeholder solver used when no advection term is requested: its
%> RHS evaluation is a no-op, so the diffusion solver alone drives
%> the solution.
%> \ingroup NdgPhys
classdef NdgNonAdvectionSolver < NdgAbstractAdvectionSolver
    
    methods
        function obj = NdgNonAdvectionSolver( phys )
            obj = obj@NdgAbstractAdvectionSolver( phys );
        end
        %> Call the flux subroutine from the NdgPhys object.
        function evaluateAdvectionRHS( obj, fphys )
            % do nothing ...
        end
    end
    
end

