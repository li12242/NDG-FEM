%> @brief Abstract solver for evaluating the 2-D numerical flux term.
%>
%> Declares the evaluate interface that concrete 2-D numerical flux
%> solvers (HLL, Roe, Lax–Friedrichs, ...) must implement.
%>
%> \ingroup SWE
%> Abstract solver for evaluating numerical flux term
classdef SWEAbstractNumFluxSolver2d
    
    methods(Abstract)
        [ fluxS ] = evaluate( obj, hmin, gra, nx, ny, fm, fp );
    end
    
end
