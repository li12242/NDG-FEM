%> @brief Dam-break benchmark on a separated uniform mesh.
%
%> A two-rarefaction Riemann problem that separates the flow: both
%> sides move away (ul = 0 to the left, ur = 40 to the right) and
%> the middle is drawn to vacuum (the exact field between the two
%> rarefaction fans is dry). The exact solution is the self-similar
%> field through the two acoustic invariants.
%
%> See DamBreakPreBalancedUniformMesh2d for the shared option set
%> and the constructor pattern; this child builds the mesh of the
%> domain [-200, 400] x [-10, 10], runs to t = 6 with the LF flux
%> and takes the initial field as the t -> 0+ limit of the exact
%> solution.
%
% ======================================================================
%> This class is part of the NDGOM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef DamBreakSepUniformMesh2d < DamBreakPreBalancedUniformMesh2d

    properties(Constant)
        %> initial water depth
        hl = 5
        hr = 10
        ul = 0
        ur = 40
    end

    methods
        function obj = DamBreakSepUniformMesh2d(N, M, cellType)
            mesh = makeUniformMesh(N, M, cellType);
            obj = obj@DamBreakPreBalancedUniformMesh2d( mesh, 6, ...
                enumSWENumFlux.LF );
        end

        function verifySection( obj )
            Ng = 100;
            xg = linspace(-200, 400, Ng)'; yg = zeros(Ng, 1);
            pos = makeNdgPostProcessFromNdgPhys( obj );
            fphy = obj.fphys;
            fphyInterp = pos.interpolatePhysFieldToGaugePoint( fphy, xg, yg, yg );
            fext = obj.getExactFunction( obj.getOption('finalTime') );
            fextInterp = pos.interpolatePhysFieldToGaugePoint( fext, xg, yg, yg );
            figure('Color', 'w');
            subplot( 2, 2, [1,3] ); hold on; grid on; box on;
            plot( xg, fphyInterp(:,1), 'b.-' );
            plot( xg, fextInterp(:,1), 'r.-' );
            subplot( 2, 2, 2 ); hold on; grid on; box on;
            plot( xg, fphyInterp(:,2), 'b.-' );
            plot( xg, fextInterp(:,2), 'r.-' );
            subplot( 2, 2, 4 ); hold on; grid on; box on;
            uphyInterp = fphyInterp(:,2)./fphyInterp(:,1);
            uextInterp = fextInterp(:,2)./fextInterp(:,1);
            plot( xg, uphyInterp, 'b.-' );
            plot( xg, uextInterp, 'r.-' );
        end
    end

    methods(Access=protected)
        function fphys = setInitialField( obj )
            fphys = getExactFunction(obj, 0);
        end

        function fphys = getExactFunction( obj, time )
            al = sqrt( obj.gra * obj.hl );
            cl = 2*al;
            Sl = obj.ul + cl;
            ar = sqrt( obj.gra * obj.hr );
            cr = 2*ar;
            Sr = obj.ur - cr;

            fphys = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                fphys{m} = zeros( mesh.cell.Np, mesh.K, obj.Nfield );
                atemp = zeros( mesh.cell.Np, mesh.K);
                utemp = zeros( mesh.cell.Np, mesh.K);
                spe = (mesh.x - obj.damPosition)/max(time, realmin); % guard div-by-0 at time == 0

                ind = (spe <= obj.ul - al);
                atemp( ind ) = sqrt( obj.hl * obj.gra );
                utemp( ind ) = obj.ul;

                ind = ( (obj.ul - al) < spe ) & ( spe <= Sl );
                atemp( ind ) = ( obj.ul + cl - spe(ind) )/3;
                utemp( ind ) = ( obj.ul + cl + 2* spe(ind) )/3;

                ind = ( Sl <= spe ) & ( spe < Sr );
                atemp( ind ) = 0;
                utemp( ind ) = 0;

                ind = ( Sr <= spe ) & ( spe < (obj.ur + ar) );
                atemp( ind ) = ( spe(ind) - obj.ur + cr )/3;
                utemp( ind ) = ( 2*spe(ind) + obj.ur - cr )/3;

                ind = ( (obj.ur + ar) <= spe );
                atemp( ind ) = ar;
                utemp( ind ) = obj.ur;

                fphys{m}(:, :, 1) = atemp.^2 / obj.gra;
                fphys{m}(:, :, 2) = fphys{m}(:, :, 1) .* utemp;
            end
        end
    end

end

function [ mesh ] = makeUniformMesh(N, M, type)
bctype = [...
    enumBoundaryCondition.SlipWall, ...
    enumBoundaryCondition.SlipWall, ...
    enumBoundaryCondition.ZeroGrad, ...
    enumBoundaryCondition.ZeroGrad];

if (type == enumStdCell.Tri)
    mesh = makeUniformTriMesh(N, [-200, 400], [-10, 10], M, 2, bctype);
elseif(type == enumStdCell.Quad)
    mesh = makeUniformQuadMesh(N, [-200, 400], [-10, 10], M, 2, bctype);
else
    msgID = [mfilename, ':inputCellTypeError'];
    msgtext = 'The input cell type should be enumStdCell.Tri or enumStdCell.Quad.';
    ME = MException(msgID, msgtext);
    throw(ME);
end
end% func
