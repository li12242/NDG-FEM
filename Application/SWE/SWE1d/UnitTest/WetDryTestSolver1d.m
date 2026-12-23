%======================================================================
%> @brief One-dimensional SWE test solver with a partially wet field.
%>
%> The initial water depth is h(x) = max(0, 0.5 - x) on the flat-bottom
%> domain [-1, 1], so the mesh contains wet, dry and partially wet
%> cells. It is used by SWEWetDryTest1d to verify the wet/dry
%> classification in matUpdateWetDryState.
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
classdef WetDryTestSolver1d < SWEWD1d

    properties (Constant)
        %> wet/dry depth threshold
        hmin = 1e-4
        %> gravity acceleration
        gra = 9.81
    end

    methods
        function obj = WetDryTestSolver1d( N, K )
            bctype = [enumBoundaryCondition.ZeroGrad, ...
                enumBoundaryCondition.ZeroGrad];
            mesh = makeUniformMesh1d( N, [-1, 1], K, bctype );
            obj = obj@SWEWD1d();
            obj.initPhysFromOptions( mesh );
        end
    end

    methods (Access = protected)
        function fphys = setInitialField( obj )
            fphys = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                fphys{m} = zeros( mesh.cell.Np, mesh.K, obj.Nfield );
                fphys{m}(:,:,1) = max( 0, 0.5 - mesh.x ); % water depth
                % hu = 0 and z = 0 are already set
            end
        end

        function option = setOption( obj, option )
            ftime = 0.1;
            option('startTime') = 0.0;
            option('finalTime') = ftime;
            option('outputIntervalType') = enumOutputInterval.DeltaTime;
            option('outputTimeInterval') = ftime;
            option('outputCaseName') = 'WetDryTest1d';
            option('temporalDiscreteType') = enumTemporalDiscrete.RK45;
            option('limiterType') = enumLimiter.None;
            option('equationType') = enumDiscreteEquation.Strong;
            option('integralType') = enumDiscreteIntegral.QuadratureFree;
            option('NumFluxType') = enumSWENumFlux.ROE;
        end
    end
end
