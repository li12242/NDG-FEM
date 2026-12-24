%> @brief 1-D shallow water solver with the well-balanced wet/dry treatment.
%>
%> Extends the pre-balanced 1-D model with the wet/dry state
%> classification of Li (2018), labelling every element as wet, dry,
%> partially wet dam-break or partially wet flood, and re-applies
%> the wet/dry update in the post-process of each stage.
%>
%> \ingroup SWE
classdef SWEWD1d < SWEPreBalanced1d
    
    methods
        function [ E ] = matEvaluateFlux( obj, mesh, fphys )
            [ E ] = mxEvaluateFlux1d( obj.hmin, obj.gra, mesh.EToR, fphys );
        end
    end
    
    methods( Access = protected )
        
        function matEvaluateTopographySourceTerm( obj, fphys )
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                obj.frhs{m} = obj.frhs{m} + mxEvaluateSourceTopography1d...
                    ( obj.gra, mesh.EToR, fphys{m}, obj.zGrad{m} );
            end
        end
        
        function [ fphys ] = matEvaluatePostFunc(obj, fphys)
            obj.matUpdateWetDryState( fphys );
        end% func
        

                
        function matUpdateWetDryState(obj, fphys)
            for m = 1:obj.Nmesh
                
                mesh = obj.meshUnion(m);
                % wet part
                wetflg = all( fphys{m}(:,:,1) > obj.hmin );
                mesh.EToR( wetflg ) = int8( enumSWERegion.Wet );
                % dry part
                dryflag = all( fphys{m}(:,:,1) < obj.hmin );
                mesh.EToR( dryflag ) = int8( enumSWERegion.Dry );
                % partial wet part
                pwlg = ( ~wetflg ) & ( ~dryflag ); %Nwd = sum( flg );
                % dram-break type or flood type
                dblg = max( fphys{m}(:,:,1) + fphys{m}(:,:,3) ) ...
                    > max( fphys{m}(:,:,3) );
                pdblg = dblg & pwlg;
                pflg = (~dblg) & pwlg;
                mesh.EToR( pdblg ) = int8( enumSWERegion.PartialWetDamBreak );
                mesh.EToR( pflg ) = int8( enumSWERegion.PartialWetFlood );
                %mesh.EToR( flg ) = int8( enumSWERegion.PartialWet );
            end
        end% func
    end
    
end

