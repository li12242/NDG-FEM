%> @brief Null bottom-friction solver of the SWE.
%>
%> The evaluateFrictionTermRHS method leaves the right-hand side
%> untouched, so friction can be switched off without changing the
%> solver call chain.
%>
%> \ingroup SWE
classdef NonFrictionTermSolver < AbstractFrictionTermSolver
    
    methods
        function evaluateFrictionTermRHS( obj, physClass, fphys )
            % do nothing ...
        end
    end
    
end


