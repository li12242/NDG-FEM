%> @brief Lax–Friedrichs numerical flux solver for the 2-D SWE.
%>
%> The evaluate method dispatches to the mxEvaluate mex routine; a pure
%> MATLAB fallback of the local Lax–Friedrichs flux is kept in
%> LFNumFluxTerm (see Giraldo et al., 2002).
%>
%> \ingroup SWE
classdef SWELFNumFluxSolver2d
    
    methods
        function [ fluxS ] = evaluate( obj, hmin, gra, nx, ny, fm, fp )
            fluxS = mxEvaluate( hmin, gra, nx, ny, fm, fp );
            % fluxS = obj.LFNumFluxTerm( hmin, gra, fm, fp, nx, ny );
        end
    end
    
    methods( Access = protected )
        
        function E = NodalFluxTerm( obj, gra, h, hu, hv )
            E(:, :, 1) = hu;
            E(:, :, 2) = 0.5 * gra * h.^2 + hu.^2 ./ h;
            E(:, :, 3) = hu .* hv ./ h;
        end
        
        function [ FluxS ] = LFNumFluxTerm( obj, hmin, gra, fm, fp, nx, ny )
            % normal flux
            qnM = + fm(:, :, 2) .* nx + fm(:, :, 3) .* ny;
            qvM = - fm(:, :, 2) .* ny + fm(:, :, 3) .* nx;
            qnP = + fp(:, :, 2) .* nx + fp(:, :, 3) .* ny;
            qvP = - fp(:, :, 2) .* ny + fp(:, :, 3) .* nx;
            
            % evaluate local eigenvalues of the flux Jacobian
            lamda = max( ...
                sqrt( gra * fm(:, :, 1) ) + sqrt( qnM.^2 + qvM.^2 )./fm(:, :, 1), ...
                sqrt( gra * fp(:, :, 1) ) + sqrt( qnP.^2 + qvP.^2 )./fp(:, :, 1) );
            
            EM = obj.NodalFluxTerm( gra, fm(:, :, 1), qnM, qvM );
            EP = obj.NodalFluxTerm( gra, fp(:, :, 1), qnP, qvP );
            
            FluxS(:, :, 1) = ( EM(:, :, 1) + EP(:, :, 1) ) .* 0.5 ...
                - lamda .* ( fp(:, :, 1) - fm(:, :, 1) );
            Fqn = ( EM(:, :, 2) + EP(:, :, 2) ) .* 0.5 - lamda .* ( qnP - qnM );
            Fqv = ( EM(:, :, 3) + EP(:, :, 3) ) .* 0.5 - lamda .* ( qvP - qvM );
            
            FluxS(:, :, 2) = (Fqn .* nx - Fqv .* ny);
            FluxS(:, :, 3) = (Fqn .* ny + Fqv .* nx);
        end
    end
    
end

