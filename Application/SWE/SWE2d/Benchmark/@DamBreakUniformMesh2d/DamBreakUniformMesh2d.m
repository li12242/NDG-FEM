%> @brief Shared skeleton of the rotating-channel dam-break benchmarks.
%
%> The wet-bed and the dry-bed dam-break benchmarks differ only in
%> the downstream state and a few numerics: the geometry, the mesh
%> and the option skeleton are the same, and the exact solution is
%> the same self-similar Riemann problem, with the dry bed as the
%> hr -> 0 limit of the wet one. This class carries the shared
%> skeleton:
%>
%>   - the rotating uniform mesh of the channel [0, 1000] x [-10, 10]
%>     with the dam at x = 500;
%>   - the option set of the benchmarks (RK45 in time, the strong
%>     form with the quadrature-free integral and the vertex limiter);
%>   - the exact solution through the shared getExactDamBreak1d
%>     (the wet and the dry branch);
%>   - the initial field as the t -> 0+ limit of that solution.
%>
%> The children provide the wet/dry depth threshold hmin (the
%> abstract constant of the SWE) and set the parameters they differ
%> in: the downstream depth h1, the cross-channel sections, the
%> numerical flux (through the constructor, they shape the mesh and
%> the options) and their own post-processing.
%
% ======================================================================
%> This class is part of the NDGOM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef DamBreakUniformMesh2d < SWEConventional2d

    properties ( Abstract, Constant )
        %> wet/dry depth threshold (provided by the children)
        hmin
    end

    properties ( Constant )
        %> gravity acceleration
        gra = 9.8
        %> dam position
        damPosition = 500
        %> water depth at the upstream (left)
        h0 = 10
    end

    properties ( SetAccess = protected )
        %> rotation angle of the channel
        theta
        %> water depth at the downstream (right); 0 = the dry bed
        h1 = 0
        %> cross-channel sections of the rotating mesh
        ny = 2
        %> final time
        endTime = 20
        %> limiter type
        limiterKind = enumLimiter.Vert
        %> numerical flux type
        numFlux = enumSWENumFlux.LF
    end

    methods
        function obj = DamBreakUniformMesh2d( N, M, cellType, theta, ny, numFlux, h1 )
            %> the mesh and the options are shaped by ny and numFlux,
            %> and the initial field by h1, so all three must be set
            %> before the initialization
            obj = obj@SWEConventional2d();
            obj.theta = theta;
            if ( nargin > 4 )
                obj.ny = ny;
            end
            if ( nargin > 5 && ~isempty( numFlux ) )
                obj.numFlux = numFlux;
            end
            if ( nargin > 6 )
                obj.h1 = h1;
            end
            mesh = makeUniformMesh( N, M, cellType, obj.ny, theta );
            obj.initPhysFromOptions( mesh );
        end

        %> the exact solution of the Riemann problem (public: the
        %> dry-bed benchmark used to expose it and run_dbd2d calls it)
        fphys = getExactFunction( obj, time )
    end

    methods ( Access = protected )
        function fphys = setInitialField( obj )
            fphys = getExactFunction( obj, 0 );
        end

        function [ option ] = setOption( obj, option )
            ftime = obj.endTime;
            outputIntervalNum = 50;
            option('startTime') = 0.0;
            option('finalTime') = ftime;
            option('outputIntervalType') = enumOutputInterval.DeltaTime;
            option('outputTimeInterval') = ftime/outputIntervalNum;
            option('outputCaseName') = class( obj );
            option('temporalDiscreteType') = enumTemporalDiscrete.RK45;
            option('limiterType') = obj.limiterKind;
            option('equationType') = enumDiscreteEquation.Strong;
            option('integralType') = enumDiscreteIntegral.QuadratureFree;
            option('NumFluxType') = obj.numFlux;
        end
    end
end

function [ mesh ] = makeUniformMesh( N, M, type, ny, theta )
bctype = [...
    enumBoundaryCondition.ZeroGrad, ...
    enumBoundaryCondition.ZeroGrad, ...
    enumBoundaryCondition.SlipWall, ...
    enumBoundaryCondition.SlipWall];

if ( type == enumStdCell.Tri )
    mesh = makeUniformRotationTriMesh( N, [0, 1000], [-10, 10], ...
        M, ny, bctype, 500, 0, theta );
elseif ( type == enumStdCell.Quad )
    mesh = makeUniformRotationQuadMesh( N, [0, 1000], [-10, 10], ...
        M, ny, bctype, 500, 0, theta );
else
    msgID = [mfilename, ':inputCellTypeError'];
    msgtext = 'The input cell type should be enumStdCell.Tri or enumStdCell.Quad.';
    ME = MException( msgID, msgtext );
    throw( ME );
end
end% func
