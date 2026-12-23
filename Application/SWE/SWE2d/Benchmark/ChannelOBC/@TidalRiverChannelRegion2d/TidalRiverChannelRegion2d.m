classdef TidalRiverChannelRegion2d < TidalRiverChannel2d
    
    properties( Constant )
        %> left position of channel
        ChLeft = - 28e3 * 2; % domain length = wave length * lambda
        %> right position of channel
        ChRight = - 28e3 * 1;
    end
    
    properties
        largeResult
        largeTime
    end
    
    properties ( Access = private )
        %> nested results on the boundary edge nodes of each mesh,
        %> Ntime x Nvar x (Nfp*Ne)
        boundaryResult
    end
    
    methods( Access = protected, Static  )
        %> set open boundary condition
        function obtype = setOpenBoundaryCondition( )
            obtype = [ enumBoundaryCondition.Flather, enumBoundaryCondition.NonLinearFlatherDepth ];
        end
    end
    
    methods( Access = public )
        function obj = TidalRiverChannelRegion2d( N, M, largeSolver )
            obj = obj@TidalRiverChannel2d( N, M );
            
            % the nested results are read from the output of the
            % large domain solver
            obj.largeResult = NdgPostProcess( ...
                largeSolver.meshUnion, ...
                largeSolver.getOption('outputCaseName') );
            obj.largeTime = obj.largeResult.time{1};
            obj.AccessLargeResult();
        end
        
        function checkGaugePoint( obj )
            for fld = 1:3
                Ng = 3;
                xg = linspace( obj.ChLeft, obj.ChRight, Ng )';
                yg = obj.ChWidth / 2 * ones( Ng, 1 );

                gaugeLargeResult = ...
                    obj.largeResult.interpolateOutputResultToGaugePoint( xg, yg, yg );

                figure;
                for n = 1:Ng % plot large depth
                    subplot( Ng, 1, n );
                    plot( obj.largeTime, gaugeLargeResult(:, fld, n), 'r.-', ...
                        'LineWidth', 2 );
                    grid on; hold on; box on;
                    xlabel('Time (s)', 'Interpreter', 'latex','FontSize', 16);
                    if fld == 1
                        ylabel('Depth (m)', 'Interpreter', 'latex','FontSize', 16);
                    else
                        ylabel('Flux ($\mathrm{m}^2/\mathrm{s}$)', ...
                            'Interpreter', 'latex','FontSize', 16);
                    end
                end

                pos = makeNdgPostProcessFromNdgPhys( obj );
                gaugeResult = pos.interpolateOutputResultToGaugePoint( xg, yg, yg );
                for n = 1:Ng % plot large depth
                    subplot( Ng, 1, n );
                    plot( pos.time{1}, gaugeResult(:, fld, n), 'b.-', ...
                        'LineWidth', 1 );
                end
                legend({'Large', 'Regional'}, 'box', 'off', ...
                    'Location', 'NorthWest', ...
                    'FontSize', 16, ...
                    'Interpreter', 'latex');
            end
        end
    end
    
    methods( Access = private )
        function AccessLargeResult( obj )
            % interpolate the large domain results on all the boundary
            % edge nodes of the regional mesh, see
            % NdgHaloEdge2d/assembleNodeProject for the node layout
            obj.boundaryResult = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                edge = obj.meshUnion(m).BoundaryEdge;
                obj.boundaryResult{m} = ...
                    obj.largeResult.interpolateOutputResultToGaugePoint ...
                    ( edge.xb(:), edge.yb(:), edge.yb(:) );
            end
        end
        
        function mesh = makeUniformMesh( obj, N, M )
            obtype = obj.setOpenBoundaryCondition();
            bctype = [ enumBoundaryCondition.SlipWall, enumBoundaryCondition.SlipWall, ...
                obtype(1), obtype(2) ];
            mesh = makeUniformQuadMesh(N, ...
                [-obj.ChLength, 0], [0, obj.ChWidth], M, 1, bctype);
        end% func
    end
    
    methods( Access = protected )
        function fphys = setInitialField( obj )
            fphys = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                fphys{m} = zeros( mesh.cell.Np, mesh.K, obj.Nfield );
                fphys{m}(:, :, 1) = + obj.H;
                fphys{m}(:, :, 4) = - obj.H;
            end
        end
        
        function matUpdateExternalField( obj, time, fphys )
            % find previous input boundary time step
            [ idP ] = find( obj.largeTime <= time, 1, 'last' );
            % find next input boundary time step
            [ idN ] = find( obj.largeTime > time, 1, 'first' );
            
            if isempty( idP )
                idP = 1;
                delta_time_P = 0;
            else
                delta_time_P = abs( time - obj.largeTime(idP) );
            end
            
            if isempty( idN )
                idN = numel( obj.largeTime );
                delta_time_N = 0;
            else
                delta_time_N = abs( obj.largeTime(idN) - time );
            end
            
            if ( delta_time_P + delta_time_N ) == 0
                % time coincides with the last recorded step
                alpha_P = 0.5;
                alpha_N = 0.5;
            else
                % linear interpolation between the two surrounding steps:
                % the nearer step gets the larger weight
                alpha_P = delta_time_N / ( delta_time_P + delta_time_N );
                alpha_N = delta_time_P / ( delta_time_P + delta_time_N );
            end
            
            obj.AccessBoundaryLargeResult( idP, idN, alpha_P, alpha_N );
        end
        
        function [ option ] = setOption( obj, option )
            ftime = 1.3 * ( obj.ChRight - obj.ChLeft ) * 9 / sqrt( obj.gra * obj.H );
            outputIntervalNum = 500;
            option('startTime') = 0.0;
            option('finalTime') = ftime;
            option('outputIntervalType') = enumOutputInterval.DeltaTime;
            option('outputTimeInterval') = ftime/outputIntervalNum;
            option('outputCaseName') = ...
                [mfilename, '.', num2str(obj.meshUnion.cell.N)];
            option('temporalDiscreteType') = enumTemporalDiscrete.RK22;
            option('limiterType') = enumLimiter.None;
            option('equationType') = enumDiscreteEquation.Strong;
            option('integralType') = enumDiscreteIntegral.QuadratureFree;
            option('CoriolisType') = enumSWECoriolis.None;
            option('WindType') = enumSWEWind.None;
            option('FrictionType') = enumSWEFriction.None;
        end
    end
    
    methods( Access = private )
        function AccessBoundaryLargeResult( obj, idP, idN, alphaP, alphaN )
            for m = 1:obj.Nmesh
                edge = obj.meshUnion(m).BoundaryEdge;
                resP = obj.boundaryResult{m}( idP, :, : ); % 1 x Nvar x Ng
                resN = obj.boundaryResult{m}( idN, :, : );
                temp = alphaP .* resP + alphaN .* resN;
                
                [ Nfp, Ne ] = size( edge.xb );
                for fld = 1:obj.Nvar
                    obj.fext{m}(:,:,fld) = ...
                        reshape( temp(1, fld, :), Nfp, Ne );
                end
            end
        end
    end
    
end

