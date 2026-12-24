%> @brief Evaluate the source terms of the 2-D SWE model.
%>
%> Adds the topography, Coriolis, bottom-friction and wind source
%> terms to the right-hand side of the 2-D solver.
%>
%> \ingroup SWE
function matEvaluateSourceTerm( obj, fphys )
% frhs = frhs + BottomTerm
obj.matEvaluateTopographySourceTerm( fphys );
% frhs = frhs + CoriolisTerm
obj.coriolisSolver.evaluateCoriolisTermRHS(obj, fphys);
% frhs = frhs + FrictionTerm
obj.frictionSolver.evaluateFrictionTermRHS(obj, fphys);
% frhs = frhs + WindTerm
obj.windSolver.evaluateWindTermRHS(obj, fphys);
end