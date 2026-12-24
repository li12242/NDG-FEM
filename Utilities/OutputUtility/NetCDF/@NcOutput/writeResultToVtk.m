%> @brief Write a given field of one output step to a VTK file.
%> \ingroup Utilities

function writeResultToVtk(obj, step, field)
%myFun - Description
%
% Syntax: output = myFun(input)
%
% Long description

obj.vtkOutput.outputStepResult( step, field );
end