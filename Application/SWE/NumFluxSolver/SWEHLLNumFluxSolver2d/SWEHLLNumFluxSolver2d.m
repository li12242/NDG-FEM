%> @brief HLL numerical flux solver for the 2-D SWE.
%>
%> The evaluate method dispatches to the mxEvaluate mex routine that
%> computes the HLL approximate Riemann flux across each edge.
%>
%> \ingroup SWE
classdef SWEHLLNumFluxSolver2d < SWEAbstractNumFluxSolver2d
    
    methods
        function [ fluxS ] = evaluate( obj, hmin, gra, nx, ny, fm, fp )
            fluxS = mxEvaluate( hmin, gra, nx, ny, fm, fp );
        end
    end
    
end

