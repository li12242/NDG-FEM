%> @brief Write the result of one output step and field to a VTK file.
%>
%> The field is read back from the NetCDF file with readOutputResult
%> and then written through the VTK output object.
%> \ingroup Utilities

function writeOutputResultToVtk( obj, step, fieldId )
%WRITEOUTPUTRESULTTOVTK Write one output step into a VTK file
%   Detailed explanation goes here

field = obj.readOutputResult( step );
obj.vtkOutput.outputStepResult( step, field(:, :, fieldId) );

end

