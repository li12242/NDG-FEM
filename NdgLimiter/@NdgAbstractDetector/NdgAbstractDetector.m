%> @brief The abstract troubled-cell detector class.
%>
%> The class holds the mesh union and leaves the troubled-cell
%> assembly (assembleTroubleCell) to the concrete subclasses.
%>
%> \ingroup NdgLimiter
classdef NdgAbstractDetector < handle
    
    properties
        meshUnion
        Nmesh
    end
    
    methods
        function obj = NdgAbstractDetector( meshUnion )
            obj.Nmesh = numel( meshUnion );
            obj.meshUnion = meshUnion;
        end
    end
    
    methods( Abstract )
        flg = assembleTroubleCell( obj, fphys, fldId )            
    end
    
end

