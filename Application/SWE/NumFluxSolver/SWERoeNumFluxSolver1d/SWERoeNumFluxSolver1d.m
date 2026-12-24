%> @brief Roe numerical flux solver for the 1-D SWE.
%>
%> The evaluate method dispatches to the mxEvaluate mex routine that
%> computes the Roe-average approximate Riemann flux across each edge.
%>
%> \ingroup SWE
classdef SWERoeNumFluxSolver1d < SWEAbstractNumFluxSolver1d
    methods 
        function [ fluxS ] = evaluate( obj, hmin, gra, nx, fm, fp )
            fluxS = mxEvaluate( hmin, gra, nx, fm, fp );
        end
    end
end 