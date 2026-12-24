function outputResult(obj, time, field)
%outputResult - Description
%
% Syntax: outputResult(obj, time, field)
%
% Long description
    
obj.outputStepResult( obj, obj.outputStep, field );
% the legacy fprintf-based VTK writer was removed; the result is
% written through outputStepResult

obj.outputStep = obj.outputStep + 1;
end