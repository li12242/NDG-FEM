%> @brief Apply the slope limiter to the conservative variables.
%>
%> Delegates the limiting of the 1-D physical fields to the
%> limiter solver selected in the options.
%>
%> \ingroup SWE
function [ fphys ] = matEvaluateLimiter( obj, fphys )
[ fphys ] = obj.limiterSolver.apply( obj, fphys );
end
