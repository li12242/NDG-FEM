%> @brief Null Coriolis term solver of the SWE.
%>
%> The evaluateCoriolisTermRHS method leaves the right-hand side
%> untouched, so the Coriolis force can be switched off without
%> changing the solver call chain.
%>
%> \ingroup SWE
classdef NonCoriolisTermSolver < AbstractCoriolisTermSolver
    
    methods
        function evaluateCoriolisTermRHS( obj, physClass, fphys )
            % do nothing ...
        end
    end
    
end

