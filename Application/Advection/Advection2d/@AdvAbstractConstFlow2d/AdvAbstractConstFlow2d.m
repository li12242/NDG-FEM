%> @brief Abstract base class for 2-D advection solvers with a constant flow field.
%>
%> Advection of a scalar by the constant velocity (u0, v0) declared by
%> concrete subclasses, with upwind surface numerical flux, edge- and
%> mesh-based surface values, and Clamped boundary handling.
%> \ingroup Advection
classdef AdvAbstractConstFlow2d < NdgPhysMat
    
    properties( Constant )
        Nfield = 1
        Nvar = 1
        varFieldIndex = 1
    end
        
    properties( Abstract, Constant )
        u0
        v0
    end
    
    methods
        function obj = AdvAbstractConstFlow2d()
            obj = obj@NdgPhysMat();
        end
    end
    
    methods( Hidden )
        

        function [fm, fp] = matEvaluateSurfValue( obj, edge, fphys )
            % edge-based surface value used by the edge-type solvers
            [fm, fp] = edge.matEvaluateSurfValue( fphys );
        end
        
        function [fm, fp] = matEvaluateSurfaceValue( obj, mesh, fphys, fext )
            fm = fphys( mesh.eidM );
            fp = fphys( mesh.eidP );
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
                fp(ind) = fe(ind);
            end
        end
        
        function [E, G] = matEvaluateFlux( obj, mesh, fieldValue )
            E = obj.u0 .* fieldValue;
            G = obj.v0 .* fieldValue;
        end
        
        function [ fluxS ] = matEvaluateSurfNumFlux( obj, mesh, nx, ny, fm, fp )
            [ uNorm ] = obj.u0.* nx + obj.v0.* ny;
            sign_um = sign( uNorm );
            fluxS = ( fm.*( sign_um + 1 )*0.5 + fp.*( 1 - sign_um  )*0.5 ).*uNorm;
        end
        
        function [ flux ] = matEvaluateSurfFlux( obj, mesh, nx, ny, fm )
            Em = fm .* obj.u0;
            Gm = fm .* obj.v0;
            flux = Em .* nx + Gm .* ny;
        end
        
        function [ fM, fP ] = matImposeBoundaryCondition( obj, edge, nx, ny, fM, fP, fext )
            fP = edge.imposeExteriorValue( fP, fext, ...
                enumBoundaryCondition.Clamped );
        end
        
    end
    
    methods( Access = protected )
        
        function matUpdateExternalField( obj, time, fphys )
            % the external field is evaluated on the boundary edge
            % nodes, so the Clamped boundary condition uses the true
            % exterior state instead of the zero initial value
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

