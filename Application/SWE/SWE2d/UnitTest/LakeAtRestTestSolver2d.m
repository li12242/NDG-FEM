%======================================================================
%> @brief Two-dimensional SWE test solver for a lake at rest.
%>
%> The initial condition is a still lake over a smooth Gaussian bottom
%> bump on the unit square,
%>     z(x, y)  = 0.25 * exp(-((x-0.5)^2 + (y-0.5)^2)/0.05),
%>     eta(x,y) = 0.5 (constant free surface elevation),
%>     h = eta - z,  hu = hv = 0,
%> with zero-gradient boundary conditions. It is used by
%> SWEWellBalancedTest2d to verify that the pre-balanced scheme
%> preserves the still-water equilibrium.
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
classdef LakeAtRestTestSolver2d < SWEPreBalanced2d

    properties (Constant)
        %> wet/dry depth threshold
        hmin = 1e-4
        %> gravity acceleration
        gra = 9.81
        %> constant free surface elevation
        eta0 = 0.5
    end

    methods
        function obj = LakeAtRestTestSolver2d( N, M )
            bctype = [...
                enumBoundaryCondition.ZeroGrad, ...
                enumBoundaryCondition.ZeroGrad, ...
                enumBoundaryCondition.ZeroGrad, ...
                enumBoundaryCondition.ZeroGrad];
            mesh = makeUniformQuadMesh( N, [0, 1], [0, 1], M, M, bctype );
            obj = obj@SWEPreBalanced2d();
            obj.initPhysFromOptions( mesh );
        end
    end

    methods (Access = protected)
        function fphys = setInitialField( obj )
            fphys = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                z = 0.25*exp( -((mesh.x - 0.5).^2 + (mesh.y - 0.5).^2)/0.05 );
                fphys{m} = zeros( mesh.cell.Np, mesh.K, obj.Nfield );
                fphys{m}(:,:,1) = obj.eta0 - z; % water depth
                fphys{m}(:,:,4) = z;             % bottom elevation
                fphys{m}(:,:,5) = obj.eta0;      % free surface elevation
                % hu = hv = 0 are already set
            end
        end

        function option = setOption( obj, option )
            ftime = 0.1;
            option('startTime') = 0.0;
            option('finalTime') = ftime;
            option('outputIntervalType') = enumOutputInterval.DeltaTime;
            option('outputTimeInterval') = ftime;
            option('outputCaseName') = 'LakeAtRestTest2d';
            option('temporalDiscreteType') = enumTemporalDiscrete.RK45;
            option('limiterType') = enumLimiter.None;
            option('equationType') = enumDiscreteEquation.Strong;
            option('integralType') = enumDiscreteIntegral.QuadratureFree;
            option('CoriolisType') = enumSWECoriolis.None;
            option('WindType') = enumSWEWind.None;
            option('FrictionType') = enumSWEFriction.None;
            option('NumFluxType') = enumSWENumFlux.ROE;
        end
    end
end
