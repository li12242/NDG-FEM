%> @brief Abstract base class of the bottom-friction term solvers of the SWE.
%>
%> Concrete subclasses implement evaluateFrictionTermRHS, which
%> accumulates the bottom-friction contribution into the momentum
%> right-hand side of the solver.
%>
%> \ingroup SWE
classdef AbstractFrictionTermSolver < handle
    
    properties(Constant)

    end
        
    methods(Abstract)
        frhs = evaluateFrictionTermRHS( physClass, fphys )
    end
    
end

