%> @brief The 1d TVB slope limiter.
%>
%> Cells whose boundary-value difference exceeds the TVB threshold
%> are rebuilt from their cell mean plus the generalized-minmod slope
%> of the boundary differences and the neighbour cell means.
%>
%> \ingroup NdgLimiter
classdef NdgTVB1d < NdgTVBAbstract
    %NDGTVB1D TVB slope limiter on the 1-D mesh
    %   Detailed explanation goes here
    
    properties
        h2
    end
    
    methods
        function obj = NdgTVB1d( mesh, M )
            obj = obj@NdgTVBAbstract( mesh, M );
            
            obj.h2 = cell( obj.Nmesh, 1 );
            for m = 1:obj.Nmesh
                obj.h2{m} = obj.meshUnion(m).LAV.^2 .* M;
            end
            
        end
        
        function fphys = matLimit( obj, fphys, fldId )
            [ hc, hca ] = obj.matEvaluateIntegralMean( fphys, fldId );
            
            for m = 1:obj.Nmesh
                mesh = obj.meshUnion(m);
                dh = fphys{m}( end, :, fldId ) ...
                    - fphys{m}( 1, :, fldId );
                dhl =   ( hc{m} - hca{m}(1, :) );
                dhr = - ( hc{m} - hca{m}(2, :) );
                ids = ( abs( dh ) > obj.h2{m} );
                
                if ( any( ids ) )
                    tmp = obj.minmod([dh; dhl; dhr]);
                    slope = tmp./mesh.LAV;
                    t_Q = hc{m} + slope .* ( mesh.x - mesh.xc );
                    deltaAve = hc{m} - mesh.GetMeshAverageValue( t_Q );
                    t_Q = t_Q + deltaAve;
                    fphys{m}(:, ids, fldId) = t_Q(:, ids);
                end
            end
        end
    end
    
end

