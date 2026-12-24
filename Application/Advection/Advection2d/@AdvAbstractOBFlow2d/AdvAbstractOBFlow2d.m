%> @brief Abstract base class for 2-D advection solvers with an open-boundary (outflow) flow field.
%>
%> Inherits the constant-flow flux and Clamped boundary-condition
%> implementations from AdvAbstractConstFlow2d, only fixing the
%> constructor chaining for open-boundary benchmarks.
%> \ingroup Advection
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
