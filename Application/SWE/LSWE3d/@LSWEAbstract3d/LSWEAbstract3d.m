%> @brief Abstract base class of the coupled 2-D/3-D layered SWE solvers.
%>
%> The class couples the depth-averaged 2-D PCE with the 3-D momentum
%> equation on the vertically extended mesh and drives the
%> pure-MATLAB RK45 time integrator; concrete cases supply the
%> case-specific constants and boundary kernels.
%>
%> \ingroup SWE
classdef LSWEAbstract3d < handle
    
    properties ( Constant )
        %> num of 2d physical field
        Nfield2d = 5 % [ eta, HU, HV, H, Z ]
        %> num of 3d physical field
        Nfield3d = 7 % [ u, v, w, tau_x, tau_y, H, eta ]
        %> min water depth
        hmin = 1e-4
        %> gravity acceleration
        gra = 9.81
    end
    
    properties ( Abstract, Constant )
        startTime, finalTime
        %> output time interval
        outputTimeInterval
        %> case name
        casename
        %> base vertical viscosity coefficient
        miu0
    end
    
    properties ( SetAccess = protected )
        %> num of mesh
        Nmesh
        %> 2-D fields: fphys2d on the mesh nodes (Np x K x Nfield),
        %> frhs2d likewise; fext2d on the boundary edge nodes of the
        %> 2-D mesh (Nfp x Ne x Nfield, boundary-edge order)
        fphys2d, frhs2d, fext2d
        %> 3-D fields: fphys3d on the mesh nodes (Np x K x Nfield),
        %> frhs3d likewise; fext3d on the boundary edge nodes of the
        %> 3-D mesh (Nfp x Ne x Nfield, boundary-edge order)
        fphys3d, frhs3d, fext3d
        %> horizontal mesh
        mesh2d
        %> vertical extended mesh
        mesh3d
        %> viscosity
        miu
        %> linear slip parameter
        K
        %> output file object
        outputFile
    end
    
    properties ( SetAccess = public )
        %> time interval
        dt
    end
    
    methods ( Access = public )
        function obj = LSWEAbstract3d
        end% func
        
        function matSolve( obj )
            matEvaluateRK45( obj );
        end
        
        initPhysFromOptions( obj, mesh2d, mesh3d );
        drawVerticalSlice( obj, cellId_2d, nodeId_2d, field3d )
        AnimationSurfaceLevel( obj );
    end
    
    methods ( Access = protected )
        matUpdateExternalField( obj, time, fphys2d, fphys3d );
        matUpdateOutputResult( obj, time, fphys2d, fphys3d );
        [ fphys3d ] = matEvaluateVerticalVelocity( obj, mesh3d, fphys2d, fphys3d );
    end
    
    methods ( Access = protected )
        %> evaluate boundary flux for 2d PCE (the open-channel default;
        %> a closed channel overrides it with its own kernel)
        frhs2d = EvaluatePCE2d_BoundaryKernel( obj, edge, fphys2d, fext2d )
        %> evaluate horizontal flux for 3d momentum equations (the
        %> open-channel default; a closed channel overrides it)
        frhs3d = Evaluate3d_HorizontalBoundaryKernel( obj, edge, fphys3d, fext3d )
    end
end