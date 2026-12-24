%> @brief Quadrature-free solver in weak form.
%> 
%> The weak form integrates by parts, so the volume term acts with
%> the transposed derivative matrix followed by the mass matrix,
%> M^{-1} * D' * M, which is precomputed for each mesh together
%> with the mass matrix itself.
%> \ingroup NdgPhys
classdef NdgQuadFreeWeakFormSolver < NdgQuadFreeStrongFormSolver
    %NDGQUADFREEWEAKFORMSOLVER Quadrature-free solver in weak form
    %   Detailed explanation goes here
    
    properties
        M
    end
    
    methods
        function obj = NdgQuadFreeWeakFormSolver( phys )
            obj = obj@NdgQuadFreeStrongFormSolver( phys );
            
            % the weak form integrates by parts, so the volume term acts
            % with the transposed derivative matrix followed by the mass
            % matrix, M^{-1} * D' * M (mirroring the Gauss-quadrature
            % weak-form solver, which transposes D' and applies M^{-1}
            % in the RHS assembly)
            for m = 1:phys.Nmesh
                mesh = phys.meshUnion( m );
                [ obj.Dr{m}, obj.Ds{m}, obj.Dt{m} ] ...
                    = obj.assembleDerivativeMatrix( mesh.cell );
                [ obj.M{m} ] = mesh.cell.M;
            end
        end
    end
    
    methods( Static )
        function [Dr, Ds, Dt] = assembleDerivativeMatrix( cell )
            Dr = cell.invM * cell.Dr';
            Ds = cell.invM * cell.Ds';
            Dt = cell.invM * cell.Dt';
        end
    end
    
end

