%> @brief HLL numerical flux solver for the 1-D SWE.
%>
%> The evaluate method dispatches to the mxEvaluate mex routine that
%> computes the HLL approximate Riemann flux across each edge.
%>
%> \ingroup SWE
classdef SWEHLLNumFluxSolver1d < SWEAbstractNumFluxSolver1d
    
    methods
        function [ fluxS ] = evaluate( obj, hmin, gra, nx, fm, fp )
            fluxS = mxEvaluate( hmin, gra, nx, fm, fp );
        end
    end
    
end