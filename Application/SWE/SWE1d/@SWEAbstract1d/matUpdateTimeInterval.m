%> @brief Determine the admissible time interval of the 1-D solver.
%>
%> Evaluates the maximum admissible time step on every mesh of the
%> union and returns the smallest positive one scaled by the CFL
%> number.
%>
%> \ingroup SWE
function [ dt ] = matUpdateTimeInterval( obj, fphys )
dt = nan;
for m = 1:obj.Nmesh
    N = obj.meshUnion(m).cell.N;
    
    dtm = mxUpdateTimeInterval1d( ...
        obj.hmin, ...
        obj.gra, ...
        N, ...
        obj.meshUnion(m).LAV, ...
        obj.meshUnion(m).EToR, ...
        fphys{m} );
    
    if ( dtm > 0 )
        dt = min(dt, dtm*obj.cfl);
    end
end
end% func