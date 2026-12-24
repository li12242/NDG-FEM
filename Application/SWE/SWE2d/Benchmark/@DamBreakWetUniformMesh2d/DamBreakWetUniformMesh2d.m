%> @brief Wet-bed dam-break benchmark on the rotating uniform mesh.
%
%> The wet-bed variant of the rotating-channel dam break: the
%> downstream water of the depth h1 = 2 is swept by the shock. See
%> DamBreakUniformMesh2d for the shared skeleton and
%> getExactDamBreak1d for the exact solution.
%
% ======================================================================
%> This class is part of the NDGOM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef DamBreakWetUniformMesh2d < DamBreakUniformMesh2d

    properties ( Constant )
        %> wet/dry depth threshold
        hmin = 1e-4
    end

    methods
        function obj = DamBreakWetUniformMesh2d( N, M, cellType, theta )
            %> the downstream water of the depth 2
            obj = obj@DamBreakUniformMesh2d( N, M, cellType, theta, 2, [], 2 );
        end

        function CheckSection( obj )
            Ng = 300;
            xg = linspace(0, 1000, Ng)';
            yg = zeros(Ng, 1);

            pos = Analysis2d( obj, xg, yg );
            fphyInterp = pos.InterpGaugeResult( obj.fphys );
            ftime = obj.getOption('finalTime');
            fext = obj.getExactFunction( ftime );
            fextInterp = pos.InterpGaugeResult( fext );

            figure('Color', 'w'); hold on; grid on; box on;
            plot( xg, fphyInterp(:,1), 'b.-' );
            plot( xg, fextInterp(:,1), 'r.-' );
            figure('Color', 'w'); hold on; grid on; box on;
            plot( xg, fphyInterp(:,2), 'b.-' );
            plot( xg, fextInterp(:,2), 'r.-' );
            figure('Color', 'w'); hold on; grid on; box on;
            uphyInterp = fphyInterp(:,2)./fphyInterp(:,1);
            uextInterp = fextInterp(:,2)./fextInterp(:,1);
            plot( xg, uphyInterp, 'b.-' );
            plot( xg, uextInterp, 'r.-' );
        end
    end
end
