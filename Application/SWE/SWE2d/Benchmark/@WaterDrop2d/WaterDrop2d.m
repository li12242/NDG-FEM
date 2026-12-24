classdef WaterDrop2d < SWEPreBalanced2d
    %WATERDROP2D Water-drop benchmark of the 2-D SWE
    %   Detailed explanation goes here
    
    properties(Constant)
        gra = 9.81;
        hmin = 1e-4;
    end
    
    methods
        function obj = WaterDrop2d(N, M, cellType)
            [ mesh ] = makeUniformMesh(N, M, cellType);
            obj = obj@SWEPreBalanced2d();
            obj.initPhysFromOptions( mesh );
        end
    end
    
    methods(Access=protected)
        function fphys = setInitialField( obj )
            fphys = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                fphys{m} = zeros( mesh.cell.Np, mesh.K, obj.Nfield );
                eta = 2.4*(1 + exp( -((mesh.x - 10).^2 + (mesh.y - 10).^2)/4 ));
                %fphys{m}(:,:,4) = exp( -0.05*(mesh.x - 10).^2 - 0.05*(mesh.y - 10).^2 );
                fphys{m}(:,:,1) = eta - fphys{m}(:,:,4);
            end
        end
        
        function [ option ] = setOption( obj, option )
            ftime = 0.6;
            outputIntervalNum = 10;
            option('startTime') = 0.0;
            option('finalTime') = ftime;
            option('outputIntervalType') = enumOutputInterval.DeltaTime;
            option('outputTimeInterval') = ftime/outputIntervalNum;
            option('outputCaseName') = mfilename;
            option('temporalDiscreteType') = enumTemporalDiscrete.RK45;
            option('limiterType') = enumLimiter.None;
            option('equationType') = enumDiscreteEquation.Strong;
            option('integralType') = enumDiscreteIntegral.QuadratureFree;
        end
    end
    
end

function [ mesh ] = makeUniformMesh(N, M, type)
bctype = [...
    enumBoundaryCondition.SlipWall, ...
    enumBoundaryCondition.SlipWall, ...
    enumBoundaryCondition.SlipWall, ...
    enumBoundaryCondition.SlipWall];

xlim = [0, 20];
ylim = [0, 20];
if (type == enumStdCell.Tri)
    mesh = makeUniformTriMesh(N, xlim, ylim, M, M, bctype);
elseif(type == enumStdCell.Quad)
    mesh = makeUniformQuadMesh(N, xlim, ylim, M, M, bctype);
else
    msgID = [mfile, ':inputCellTypeError'];
    msgtext = 'The input cell type should be enumStdCell.Tri or enumStdCell.Quad.';
    ME = MException(msgID, msgtext);
    throw(ME);
end
end% func

