classdef DamBreakDryUniformMesh1d < SWEConventional1d
    
    properties( Constant )
        hmin = 1e-4
        gra = 9.81
        
        x0 = 500
        h0 = 10
    end
    
    methods
        function obj = DamBreakDryUniformMesh1d( N, M )
            obj = obj@SWEConventional1d();
            [ mesh ] = makeUniformMesh( N, M );
            obj.initPhysFromOptions( mesh );
        end
        
        function TestFinalSolution( obj )
            xg = linspace( 0, 1000, 200 );
            for m = 1:1
                mesh = obj.meshUnion(m);
                subplot(2, 1, 1); hold on;
                plot( mesh.x, obj.fphys{1}(:,:,1), 'b.--' );
                [he, ue] = getExactDamBreak1d( obj.gra, obj.h0, 0, ...
                    obj.x0, xg, obj.getOption('finalTime') );
                plot( xg, he, 'go-' );
                box on; grid on;
                
                subplot(2, 1, 2); hold on;
                plot( mesh.x, obj.fphys{1}(:,:,2), 'r.--' );
                plot( xg, he.*ue, 'go-' );
                box on; grid on;
            end
        end
    end
    
    methods( Access = protected, Sealed )
        function fphys = setInitialField( obj )
            fphys = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                fphys{m} = zeros(mesh.cell.Np, mesh.K, obj.Nfield);
                ind = (mesh.xc < obj.x0);
                fphys{m}(:, ind, 1) = obj.h0;
            end
        end
        
        function [ option ] = setOption( obj, option )
            ftime = 20;
            outputIntervalNum = 50;
            option('startTime') = 0.0;
            option('finalTime') = ftime;
            option('cfl') = 1/obj.meshUnion(1).cell.N;
            option('outputIntervalType') = enumOutputInterval.DeltaTime;
            option('outputTimeInterval') = ftime/outputIntervalNum;
            option('outputCaseName') = mfilename;
            option('temporalDiscreteType') = enumTemporalDiscrete.RK45;
            option('limiterType') = enumLimiter.TVB;
            option('limiterParameter') = 1e-4;
            option('equationType') = enumDiscreteEquation.Strong;
            option('integralType') = enumDiscreteIntegral.QuadratureFree;
            option('NumFluxType') = enumSWENumFlux.ROE;
        end
        
        function [ fext ] = getExactFunction( obj, time )
            fext = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                fext{m} = zeros(mesh.cell.Np, mesh.K, obj.Nfield);
                [ h, u ] = getExactDamBreak1d( obj.gra, obj.h0, 0, ...
                    obj.x0, mesh.x, time );
                hu = h .* u;
                fext{m}(:,:,1) = h;
                fext{m}(:,:,2) = hu;
            end
        end
    end
    
end

function [ mesh ] = makeUniformMesh( N, M )
xlim = [0, 1000];
bcType = [enumBoundaryCondition.ZeroGrad, enumBoundaryCondition.ZeroGrad];
[ mesh ] = makeUniformMesh1d( N, xlim, M, bcType );
end
