%> @brief Abstract base class of the advection solvers.
%> 
%> Holds the reference to the physical object and declares the
%> abstract evaluateAdvectionRHS interface that concrete advection
%> solvers must implement.
%> \ingroup NdgPhys
classdef NdgAbstractAdvSolver < handle
    
    properties( SetAccess = protected )
        phys
    end
    
    methods
        function obj = NdgAbstractAdvSolver( phys )
            obj.phys = phys;
        end
    end
    
    methods( Abstract )
        evaluateAdvectionRHS( obj, fphys )
    end
    
end

