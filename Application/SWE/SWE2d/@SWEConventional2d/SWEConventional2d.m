%> @brief Conventional 2-D shallow water solver.
%>
%> Uses the standard flux evaluation with a dry-element masking
%> (status) and applies the positivity-preserving post-process that
%> rescales the solution around the cell means, followed by the
%> wet/dry state update.
%>
%> \ingroup SWE
classdef SWEConventional2d < SWEAbstract2d
    
    methods( Hidden )
        function [ E, G ] = matEvaluateFlux( obj, mesh, fphys )
            [ E, G ] = mxEvaluateFlux2d( obj.hmin, obj.gra, mesh.status, fphys );
        end
    end
    
    methods( Access = protected )
        function matUpdateWetDryState(obj, fphys)
            for m = 1:obj.Nmesh
                wetflag = all( fphys{m}(:,:,1) > obj.hmin );
                obj.meshUnion(m).status( ~wetflag ) = int8( enumSWERegion.Dry );
                obj.meshUnion(m).status(  wetflag ) = int8( enumSWERegion.Wet );
            end
        end
        
        function [ fphys ] = matEvaluatePostFunc(obj, fphys)
            for m = 1:obj.Nmesh
                hc = obj.meshUnion(m).GetMeshAverageValue( fphys{m}(:,:,1) );
                qxc = obj.meshUnion(m).GetMeshAverageValue( fphys{m}(:,:,2) );
                qyc = obj.meshUnion(m).GetMeshAverageValue( fphys{m}(:,:,3) );
                fphys{m}(:,:,1:3) = mxEvaluatePostFunc2d( obj.hmin, obj.gra, fphys{m}, hc, qxc, qyc );
            end
            obj.matUpdateWetDryState( fphys );
        end
        
        function matEvaluateTopographySourceTerm( obj, fphys )
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                obj.frhs{m} = obj.frhs{m} + mxEvaluateSourceTopography2d...
                    ( obj.gra, mesh.status, fphys{m}, obj.zGrad{m} );
            end
        end
    end
    
end

