%> @brief Abstract solver class for the 3-D shallow water equations.
%>
%> Declares the wet/dry depth threshold and gravity constants, the
%> physical/variable field layout, and holds the source-term, numerical
%> flux and limiter solvers used by concrete 3-D SWE solvers.
%>
%> \ingroup SWE
classdef SWEAbstract3d < handle
    %SWEABSTRACT3D Abstract solver of the 3-D SWE
    %   Detailed explanation goes here
    
    properties (Abstract, Constant)
        %> wet/dry depth threshold
        hmin
        %> gravity acceleration
        gra
    end
    
    properties ( Constant )
        %> number of physical field
        Nfield = 6
        %> number of variable field
        Nvar = 3
        %> index of variable in physical field
        varFieldIndex = [ 1, 2, 3 ]
    end
    
    properties ( SetAccess = protected )
        %> gradient of bottom elevation
        zGrad
    end
    
    properties ( SetAccess = private )
        %> solver for coriolis source term
        coriolisSolver
        %> solver for friction source term
        frictionSolver
        %> solver for wind source term
        windSolver
        %> solver for unmerical flux
        numfluxSolver
        %> limiter type
        limiterSolver
    end
    
    methods
    end
    
end

