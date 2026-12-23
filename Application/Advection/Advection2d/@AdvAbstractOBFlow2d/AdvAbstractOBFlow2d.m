classdef AdvAbstractOBFlow2d < AdvAbstractConstFlow2d
    
    methods( Access = public )
        function obj = AdvAbstractOBFlow2d()
            obj = obj@AdvAbstractConstFlow2d();
        end
    end
    
    % the Clamped boundary condition and the external-field update are
    % inherited from AdvAbstractConstFlow2d, which now evaluates the
    % external field on the boundary edge nodes itself.
end
