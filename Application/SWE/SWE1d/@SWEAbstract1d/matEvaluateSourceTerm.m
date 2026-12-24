%> @brief Evaluate the source terms of the 1-D SWE model.
%>
%> Adds the topography source term and the bottom-friction term
%> to the right-hand side of the 1-D solver.
%>
%> \ingroup SWE
function matEvaluateSourceTerm( obj, fphys )
% frhs = frhs + BottomTerm
obj.matEvaluateTopographySourceTerm( fphys );

% frhs = frhs + FrictionTerm
obj.frictionSolver.evaluateFrictionTermRHS(obj, fphys);
end