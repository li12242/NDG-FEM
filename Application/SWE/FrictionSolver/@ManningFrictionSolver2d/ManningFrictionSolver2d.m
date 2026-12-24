%> @brief Manning bottom friction solver for the 2-D SWE.
%>
%> The evaluateFrictionTermRHS method subtracts n*g*hu*|q|/h^(7/3)
%> (and the hv counterpart) from the momentum right-hand side on the
%> wet cells, with |q| the magnitude of the depth-averaged velocity.
%>
%> \ingroup SWE
classdef ManningFrictionSolver2d < AbstractFrictionTermSolver
    %MANNINGFRICTIONSOLVER2D Manning bottom friction of the 2-D SWE
    %   Detailed explanation goes here
    
    properties
        n
    end
    
    methods
        function obj = ManningFrictionSolver2d( n )
            obj.n = n;
        end% func
        
        function evaluateFrictionTermRHS( obj, physObj, fphys )

            for m = 1:physObj.Nmesh
                mesh = physObj.meshUnion(m);
                ind = (mesh.status == int8( enumSWERegion.Wet));
                
                qn  = sqrt( fphys{m}(:,ind,2).^2 + fphys{m}(:,ind,3).^2 );
                % frhs = frhs - rhu   
                physObj.frhs{m}(:,ind,2) = physObj.frhs{m}(:,ind,2) ...
                    - obj.n .* physObj.gra * fphys{m}(:,ind,2) .* qn ...
                    ./( fphys{m}(:,ind,1).^(7/3) ) ;
                
                % frhs = frhs - rhv 
                physObj.frhs{m}(:,ind,3) = physObj.frhs{m}(:,ind,3) ...
                    - obj.n .* physObj.gra * fphys{m}(:,ind,3) .* qn ...
                    ./( fphys{m}(:,ind,1).^(7/3) ) ;
            end
        end% func
    end
    
end

