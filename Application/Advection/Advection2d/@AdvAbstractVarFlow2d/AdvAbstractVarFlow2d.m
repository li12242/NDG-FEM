%> @brief Abstract base class for 2-D advection solvers with a variable flow field.
%>
%> Stores the traced scalar in field 1 and the variable velocity
%> components in fields 2-3, and implements the mat* surface-value,
%> flux, upwind numerical-flux and Clamped boundary-condition
%> routines shared by all variable-flow 2-D advection solvers.
%> \ingroup Advection
classdef AdvAbstractVarFlow2d < NdgPhysMat
    
    properties (Constant)
        %> Number of physical field
        Nfield = 3
        %> Number of variable field
        Nvar = 1
        %> field index of variable field
        varFieldIndex = 1
    end
    
    methods
        function obj = AdvAbstractVarFlow2d()
            obj = obj@NdgPhysMat();
        end
    end
    
    methods ( Hidden )
        
        function [ fm, fp ] = matEvaluateSurfValue( obj, edge, fphys )
            % edge-based surface value used by the edge-type solvers
            [ fm, fp ] = edge.matEvaluateSurfValue( fphys );
        end
        
        function [fm, fp] = matEvaluateSurfaceValue( obj, mesh, fphys, fext )
            % mesh-based surface value used by the weak-form solvers
            Nfield = size( fphys, 3 );
            Nfp = size( mesh.eidM, 1 );
            K = size( mesh.eidM, 2 );
            fm = zeros( Nfp, K, Nfield );
            fp = zeros( Nfp, K, Nfield );
            Npk = size( fphys, 1 )*size( fphys, 2 );
            for fld = 1:Nfield
                fm(:,:,fld) = fphys( mesh.eidM + (fld-1)*Npk );
                fp(:,:,fld) = fphys( mesh.eidP + (fld-1)*Npk );
            end
            % Clamped faces take the exterior field, mirroring the
            % edge-based matImposeBoundaryCondition. The external field
            % is stored on the boundary edge nodes (edge order) and is
            % assembled into the mesh (TNfp x K) layout through the
            % mesh connectivity.
            if ~isempty( fext )
                fe = mesh.assembleExteriorValue( fext, ...
                    enumBoundaryCondition.Clamped );
                ind = ( mesh.eidtype == ...
                    int8(enumBoundaryCondition.Clamped) );
                for fld = 1:Nfield
                    tmp = fp(:,:,fld);
                    g = fe(:,:,fld);
                    tmp(ind) = g(ind);
                    fp(:,:,fld) = tmp;
                end
            end
        end
        
        function [ E, G ] = matEvaluateFlux( obj, mesh, fphys )
            E = fphys(:,:,2) .* fphys(:,:,1);
            G = fphys(:,:,3) .* fphys(:,:,1);
        end
        
        function [ fluxS ] = matEvaluateSurfNumFlux( obj, mesh, nx, ny, fm, fp )
            [ uNorm ] = fm(:,:,2) .* nx + fm(:,:,3) .* ny;
            sign_um = sign( uNorm );
            fluxS = ( fm(:,:,1) .* ( sign_um + 1 ) ...
                + fp(:,:,1) .* ( 1 - sign_um  ) ) .* uNorm .* 0.5;
        end
        
        function [ flux ] = matEvaluateSurfFlux( obj, mesh, nx, ny, fm )
            Em = fm(:,:,1) .* fm(:,:,2);
            Gm = fm(:,:,1) .* fm(:,:,3);
            flux = Em .* nx + Gm .* ny;
        end
        
        function [ fm, fp ] = matImposeBoundaryCondition( obj, edge, nx, ny, fm, fp, fext )
            fp = edge.imposeExteriorValue( fp, fext, ...
                enumBoundaryCondition.Clamped );
        end
        
    end% methods
    
    methods ( Access = protected )
        
        function matUpdateExternalField( obj, time, fphys )
            % the external field is evaluated on the boundary edge nodes,
            % so the Clamped boundary condition can use the true exterior
            % state instead of the zero initial value
            for m = 1:obj.Nmesh
                edge = obj.meshUnion(m).BoundaryEdge;
                obj.fext{m} = obj.getExtFunc( edge.xb, edge.yb, time );
            end
        end
    end
    
    methods( Abstract, Access = protected )
        [ fext ] = getExtFunc( obj, x, y, time );
    end
end

