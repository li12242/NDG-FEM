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
            % is stored on the boundary edge nodes (edge order), so it
            % is mapped to the mesh (TNfp x K) layout through the edge
            % connectivity.
            if ~isempty( fext )
                edge = mesh.BoundaryEdge;
                cell = mesh.cell;
                fstart = ones( cell.Nface, 1 );
                for f = 2:cell.Nface
                    fstart(f) = fstart(f-1) + cell.Nfp(f-1);
                end
                for e = 1:edge.Ne
                    if edge.ftype(e) == enumBoundaryCondition.Clamped
                        k1 = edge.FToE(1, e); f1 = edge.FToF(1, e);
                        r1 = fstart(f1):(fstart(f1)+edge.Nfp-1);
                        fm1 = cell.Fmask(1:cell.Nfp(f1), f1);
                        [~, loc] = ismember( fm1, edge.FToN1(:, e) );
                        fp(r1, k1) = fext(loc, e);
                    end
                end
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
            ind = ( edge.ftype == enumBoundaryCondition.Clamped );
            fP(:, ind) = fext(:, ind);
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

