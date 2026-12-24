%> @brief Write the interval result of each mesh to its output file.
%> 
%> Called after every time step of the temporal loop; it extracts the
%> physical field variables of each mesh and passes them to the
%> corresponding output object.
%> \ingroup NdgPhys
function matUpdateOutputResult( obj, time, fphys )

for m = 1:obj.Nmesh
    obj.outputFile(m).outputIntervalResult( time, fphys{m}(:,:,obj.varFieldIndex) );
end

end