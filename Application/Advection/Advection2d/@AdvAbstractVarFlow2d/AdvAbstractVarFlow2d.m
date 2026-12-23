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
            % is stored on the boundary edge nodes (edge order), so it is
            % mapped to the mesh (TNfp x K) layout through the edge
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
                        for fld = 1:Nfield
                            fp(r1, k1, fld) = fext(loc, e, fld);
                        end
                    end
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
            ind = ( edge.ftype == enumBoundaryCondition.Clamped );
            fp(:, ind) = fext(:, ind);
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

