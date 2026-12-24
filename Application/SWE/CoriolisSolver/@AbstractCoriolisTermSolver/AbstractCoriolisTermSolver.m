%> @brief Abstract base class of the Coriolis term solvers of the SWE.
%>
%> Concrete subclasses implement evaluateCoriolisTermRHS, which
%> accumulates the Coriolis contribution into the momentum right-hand
%> side of the solver.
%>
%> \ingroup SWE
classdef AbstractCoriolisTermSolver < handle
    
    properties(Constant)
    end
        
    methods(Abstract)
        frhs = evaluateCoriolisTermRHS( physClass, fphys )
    end
    
end

