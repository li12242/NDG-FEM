%> @brief March the physical field with the forward Euler scheme.
%> 
%> Runs the temporal loop from "startTime" to "finalTime" with the
%> first-order explicit Euler update (the time interval is halved
%> for stability), applying the limiter and the post function after
%> every step and writing the interval result.
%> \ingroup NdgPhys
function matEvaluateEuler( obj )

Nmesh = obj.Nmesh;

time = obj.getOption('startTime');
ftime = obj.getOption('finalTime');

fphys = obj.fphys;
% init limiter and output file
hwait = NdgProgressBar( 'Runing MatSolver....' );
while( time < ftime )
    dt = obj.matUpdateTimeInterval( fphys )*0.5;
    if( time + dt > ftime )
        dt = ftime - time;
    end
    
    tloc = time + dt;
    obj.matUpdateExternalField( tloc, fphys );
    obj.matEvaluateRHS( fphys );
    
    for n = 1:Nmesh
        fphys{n}(:,:, obj.varFieldIndex) ...
            = fphys{n}(:,:, obj.varFieldIndex) + dt*obj.frhs{n};
    end
    
    fphys = obj.matEvaluateLimiter( fphys );
    fphys = obj.matEvaluatePostFunc( fphys );
    
    if usejava('desktop')
        for m = 1:obj.Nmesh
            obj.meshUnion(m).draw( fphys{m}(:,:,1) );
        end
        drawnow;
    end
    
    time = time + dt;
    obj.matUpdateOutputResult( time, fphys );
    if ~isempty( hwait )
        waitbar( time/ftime, hwait, 'Runing MatSolver....');
    end
end
if ~isempty( hwait )
    hwait.delete();
end
obj.matUpdateFinalResult( time, fphys );
obj.fphys = fphys;
end

