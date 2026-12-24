%> @brief Update the time interval
%> The default update function returns the const time interval in options
%> \ingroup NdgPhys
function dt = matUpdateTimeInterval( obj, fphys )
dt = obj.getOption('timeInterval');
end% func