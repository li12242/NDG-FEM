%> @brief Abstract base class for 3-D advection solvers with a variable flow field.
%>
%> Stores the traced scalar in field 1 and the variable velocity
%> components in fields 2-4, and implements the mat* flux, surface
%> numerical flux (upwind) and Clamped boundary-condition routines
%> shared by all variable-flow 3-D advection solvers.
%> \ingroup Advection
classdef AdvAbstractVarFlow3d < NdgPhysMat
    %ADVABSTRACTVARFLOW3D Abstract 3-D advection solver with a variable flow field
    %   Detailed explanation goes here
    
    properties(Constant)
        %> Number of physical field
        Nfield = 4
        %> Number of variable field
        Nvar = 1
        %> field index of variable field
        varFieldIndex = 1
    end
    
    methods
        function obj = AdvAbstractVarFlow3d()
            obj = obj@NdgPhysMat();
        end
    end
    
    methods ( Abstract, Access = protected )
        f_ext = getExtFunc( obj, mesh, time );
    end
    
    methods ( Hidden )

        function [ E, G, H ] = matEvaluateFlux( obj, mesh, fphys )
            E = fphys(:,:,2) .* fphys(:,:,1);
            G = fphys(:,:,3) .* fphys(:,:,1);
            H = fphys(:,:,4) .* fphys(:,:,1);
        end
        
        function [ fluxS ] = matEvaluateSurfNumFlux( obj, mesh, nx, ny, nz, fm, fp )
            [ uNorm ] = fm(:,:,2) .* nx + fm(:,:,3) .* ny + fm(:,:,4) .* nz;
            sign_um = sign( uNorm );
            fluxS = ( fm(:,:,1) .* ( sign_um + 1 ) ...
                + fp(:,:,1) .* ( 1 - sign_um  ) ) .* uNorm .* 0.5;
        end
        
        function [ flux ] = matEvaluateSurfFlux( obj, mesh, nx, ny, nz, fm )
            Em = fm(:,:,1) .* fm(:,:,2);
            Gm = fm(:,:,1) .* fm(:,:,3);
            Hm = fm(:,:,1) .* fm(:,:,4);
            flux = Em .* nx + Gm .* ny + Hm .* nz;
        end
        
        function [ fm, fp ] = matImposeBoundaryCondition( obj, edge, nx, ny, fm, fp, fext )
            ind = ( edge.ftype == 5 );
            fp(:, ind) = 0;
        end
    end
    
end

