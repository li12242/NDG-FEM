function [ fM, fP ] = matEvaluateSurfValue( obj, fphys )
%MATEVALUATESURFVALUE Evaluate both traces on the vertical side faces
%   Detailed explanation goes here

m = obj.FToM;
[ fM, fP ] = mxEvaluateSurfValue( obj.FToE, obj.FToN1, obj.FToN2, fphys{m}  );
end

