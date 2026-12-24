%> @brief Shared skeleton of the pre-balanced dam-break benchmarks.
%
%> The pre-balanced dam-break benchmarks (over a plan and over a
%> separated flow) share the option set of the family -- RK45 in
%> time, the strong form with the quadrature-free integral, the
%> vertex limiter, no Coriolis/wind/friction -- and the
%> constructor pattern: the child builds its own uniform mesh and
%> hands it over. The wet/dry threshold, the gravity and the dam
%> position are the same for the pair.
%>
%> The children differ in the domain and the boundary conditions of
%> the mesh, the final time and the numerical flux (both given to
%> the constructor), the initial field and, where available, the
%> exact solution.
%
% ======================================================================
%> This class is part of the NDGOM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef DamBreakPreBalancedUniformMesh2d < SWEPreBalanced2d

    properties ( Constant )
        %> wet/dry depth threshold
        hmin = 1e-6
        %> gravity acceleration
        gra = 9.8
        %> dam position
        damPosition = 0
        %> limiter type
        limiterKind = enumLimiter.Vert
    end

    properties ( SetAccess = protected )
        %> final time
        endTime
        %> numerical flux type
        numFlux = enumSWENumFlux.HLL
    end

    methods
        function obj = DamBreakPreBalancedUniformMesh2d( mesh, endTime, numFlux )
            %> the options are shaped by endTime and numFlux, so
            %> both must be set before the initialization
            obj = obj@SWEPreBalanced2d();
            obj.endTime = endTime;
            if ( nargin > 2 && ~isempty( numFlux ) )
                obj.numFlux = numFlux;
            end
            obj.initPhysFromOptions( mesh );
        end
    end

    methods ( Access = protected )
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
            option('CoriolisType') = enumSWECoriolis.None;
            option('WindType') = enumSWEWind.None;
            option('FrictionType') = enumSWEFriction.None;
        end
    end
end
