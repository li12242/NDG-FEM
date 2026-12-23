%> @brief Dam break problem over a plan.
%
%> This problem consider the positivity-perserving methods of the dam break
%> problem over the non-flat bottom. The exact wet/dry front and its
%> velocity is given in [1] with
%> 
%> [1] Xing Y, Zhang X, Shu C-W. Positivity-preserving high order
%> well-balanced discontinuous Galerkin methods for the shallow water
%> equations. Advances in Water Resources 2010;33:1476–93.
%
%
% ======================================================================
%> This class is part of the NDGOM software. 
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef DamBreakPlanUmiformMesh2d < SWEPreBlanaced2d
    
    properties(Constant)
        %> wet/dry depth threshold
        hmin = 1e-6
        %> gravity acceleration
        gra = 9.8
        %> Dam position
        damPosition = 0
        %> topography angle
        alpha = pi/60
    end
    
    methods
        function obj = DamBreakPlanUmiformMesh2d(N, M, cellType)
            [ mesh ] = makeUniformMesh(N, M, cellType);
            obj = obj@SWEPreBlanaced2d();
            obj.initPhysFromOptions( mesh );
        end        
    end
    methods(Access=protected)
        function fphys = setInitialField( obj )
            fphys = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                fphys{m} = zeros( mesh.cell.Np, mesh.K, obj.Nfield );
                bot = mesh.x * tan( obj.alpha );
                fphys{m}(:,:,4) = bot;
                ind = ( mesh.x < 0 );
                temp = zeros( mesh.cell.Np, mesh.K );
                temp( ind ) = 1 - bot( ind );
                fphys{m}(:,:,1) = temp;
            end
        end
        
        function [ option ] = setOption( obj, option )
            ftime = 2;
            outputIntervalNum = 50;
            option('startTime') = 0.0;
            option('finalTime') = ftime;
            option('outputIntervalType') = enumOutputInterval.DeltaTime;
            option('outputTimeInterval') = ftime/outputIntervalNum;
            option('outputCaseName') = mfilename;
            option('temporalDiscreteType') = enumTemporalDiscrete.RK45;
            option('limiterType') = enumLimiter.Vert;
            option('equationType') = enumDiscreteEquation.Strong;
            option('integralType') = enumDiscreteIntegral.QuadratureFree;
            option('CoriolisType') = enumSWECoriolis.None;
            option('WindType') = enumSWEWind.None;
            option('FrictionType') = enumSWEFriction.None;
        end
    end
    
end

function [ mesh ] = makeUniformMesh(N, M, type)
bctype = [...
    enumBoundaryCondition.ZeroGrad, ...
    enumBoundaryCondition.ZeroGrad, ...
    enumBoundaryCondition.ClampedVel, ...
    enumBoundaryCondition.ClampedVel];

xlim = [-15, 15];
ylim = [-2, 2];
if (type == enumStdCell.Tri)
    mesh = makeUniformTriMesh(N, xlim, ylim, M, 2, bctype);
elseif(type == enumStdCell.Quad)
    mesh = makeUniformQuadMesh(N, xlim, ylim, M, 2, bctype);
else
    msgID = [mfilename, ':inputCellTypeError'];
    msgtext = 'The input cell type should be enumStdCell.Tri or enumStdCell.Quad.';
    ME = MException(msgID, msgtext);
    throw(ME);
end
end% func

