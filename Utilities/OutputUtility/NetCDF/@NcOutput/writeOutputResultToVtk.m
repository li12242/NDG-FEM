function writeOutputResultToVtk( obj, step, fieldId )
%WRITEOUTPUTRESULTTOVTK Write one output step into a VTK file
%   Detailed explanation goes here

field = obj.readOutputResult( step );
obj.vtkOutput.outputStepResult( step, field(:, :, fieldId) );

end

