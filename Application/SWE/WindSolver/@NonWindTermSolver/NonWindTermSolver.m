%> @brief Null wind term solver of the SWE.
%>
%> The evaluateWindTermRHS method leaves the right-hand side
%> untouched, so the wind forcing can be switched off without
%> changing the solver call chain.
%>
%> \ingroup SWE
classdef NonWindTermSolver < AbstractWindTermSolver
    
    methods
        function evaluateWindTermRHS( obj, physClass, fphys )
            % do nothing ...
        end
    end
    
end

