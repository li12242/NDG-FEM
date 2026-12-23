classdef AdvRotationShockUniformMesh2d < AdvRotationUniformMesh2d
    
    methods
        function obj = AdvRotationShockUniformMesh2d(N, M, cellType)
            obj = obj@AdvRotationUniformMesh2d(N, M, cellType);
        end
    end
    
    methods(Access = protected)
        function fphys = setInitialField( obj )
            fphys = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion( m );
                fphys{m} = getExtFunc(obj, mesh.x, mesh.y, 0);
            end
        end
        
        function [ option ] = setOption( obj, option )
            outputIntervalNum = 50;
            option('startTime') = 0.0;
            option('finalTime') = 2.4;
            option('limiterType') = enumLimiter.Vert;
            option('outputIntervalType') = enumOutputInterval.DeltaTime;
            option('outputTimeInterval') = 2/outputIntervalNum;
            option('outputCaseName') = mfilename;
            option('temporalDiscreteType') = enumTemporalDiscrete.RK45;
            option('timeInterval') ...
                = sqrt(2)/obj.M/obj.w/(2*obj.N + 1);
            option('equationType') = enumDiscreteEquation.Weak;
            option('integralType') = enumDiscreteIntegral.QuadratureFree;
        end
        
        
        function [ x, y, r ] = getRelativeDistanceToExactPosition( obj, xi, yi, theta, time )
            %XI,YI the evaluation coordinates; X,Y the exact position of the shape
            theta = theta + obj.w*time;
            x = obj.x0 + obj.rd*cos(theta);
            y = obj.y0 + obj.rd*sin(theta);
            r  = sqrt( (xi-x).^2+(yi-y).^2 )./obj.r0;
        end
        
        %> the exact function
        function f_ext = getExtFunc(obj, x, y, time)
            [ Np, K ] = size( x );
            f_ext = zeros( Np, K, obj.Nfield );
            
            temp = zeros( Np, K );
            % The slotted cylinder
            theta = pi/2;
            [ xe, ye, r ] = obj.getRelativeDistanceToExactPosition(x, y, theta, time);
            ind = ( r<=1.0) & ( (abs(x - xe)>= 0.025) | (y-ye>=0.1) );
            temp(ind) = 1;
            % The cone
            theta = -3*pi/4;
            [ xe, ye, r ] = obj.getRelativeDistanceToExactPosition(x, y, theta, time);
            ind = ( r<=1.0);
            temp(ind) = 1 - r(ind);
            % The hump
            theta = -pi/4;
            [ xe, ye, r ] = obj.getRelativeDistanceToExactPosition(x, y, theta, time);
            ind = ( r<=1.0);
            temp(ind) = (1 + cos( r(ind)*pi ))*0.25;
            
            f_ext(:,:,1) = temp;
            f_ext(:,:,2) = obj.w.* (- y);
            f_ext(:,:,3) = obj.w.*( x );
        end% func
    end
    
end

