%> @brief Abstract base class of the wind term solvers of the SWE.
%>
%> Concrete subclasses implement evaluateWindTermRHS, which
%> accumulates the wind-stress contribution into the momentum
%> right-hand side of the solver.
%>
%> \ingroup SWE
classdef AbstractWindTermSolver < handle
    
    properties(Constant)

    end
    
    methods(Abstract)
        frhs = evaluateWindTermRHS( physClass, fphys )
    end
    
end

