%> @brief 2-D shallow water solver with a radiation open boundary condition.
%>
%> Extends the pre-balanced 2-D model with the radiation open
%> boundary condition used for computations with outgoing waves.
%>
%> \ingroup SWE
classdef SWERadiationOBC2d < SWEPreBlanced2d
    properties (SetAccess = private)
        %> radition open boundary condition
        raditionBC 
    end

    methods ( Access = public )
    end
end