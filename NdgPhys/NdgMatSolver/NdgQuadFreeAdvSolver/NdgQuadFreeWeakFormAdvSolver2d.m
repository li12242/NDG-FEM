%> @brief Quadrature-free weak-form advection RHS solver for 2-D meshes.
%> 
%> Evaluates the RHS of the advection term with the weak form on 2-D
%> meshes: the geometric factors act on the field values before the
%> mass matrix, and only the numerical surface flux is lifted.
%> \ingroup NdgPhys
classdef NdgQuadFreeWeakFormAdvSolver2d < NdgQuadFreeWeakFormSolver & ...
        NdgAbstractAdvSolver
    
    methods
        function obj = NdgQuadFreeWeakFormAdvSolver2d( phys )
            obj = obj@NdgQuadFreeWeakFormSolver( phys );
            obj = obj@NdgAbstractAdvSolver( phys );
        end
        
        %> Call the flux subroutine from the NdgPhys object.
        function evaluateAdvectionRHS( obj, fphys )
            phys = obj.phys;
            for m = 1:phys.Nmesh % calculate RHS term on each mesh
                mesh = phys.meshUnion(m);
                [ E, G ] = phys.matEvaluateFlux( mesh, fphys{m} );
                [ fm, fp ] = phys.matEvaluateSurfaceValue( mesh, fphys{m}, phys.fext{m} );
                [ fluxS ] = phys.matEvaluateSurfNumFlux( mesh, obj.nx{m}, obj.ny{m}, fm, fp );
                
                for i = 1:phys.Nvar
                    % the geometric factors act on the field values before
                    % the mass matrix, i.e. Dr' * M * (rx.*E), because the
                    % weak form integrates by parts on the reference
                    % element (mirroring the Gauss-quadrature weak form,
                    % where rxwJ.*E combines weights and field values first)
                    [ phys.frhs{m}(:,:,i) ] = ...
                        + obj.Dr{m} * ( obj.M{m} * ( obj.rx{m}.*E(:,:,i) + obj.ry{m}.*G(:,:,i) ) ) ...
                        + obj.Ds{m} * ( obj.M{m} * ( obj.sx{m}.*E(:,:,i) + obj.sy{m}.*G(:,:,i) ) ) ...
                        - ( obj.LIFT{m} * ( obj.Js{m} .* ( fluxS(:,:,i) ) ))./ obj.J{m};
                end
            end
        end
    end
    
end

