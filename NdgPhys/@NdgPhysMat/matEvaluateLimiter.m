%> @brief Apply the slope limiter to every physical field variable.
%> 
%> Loops over the variable field indices and applies the limit
%> operation of the solver's limiter object to each field.
%> \ingroup NdgPhys
function fphys = matEvaluateLimiter( obj, fphys )

for n = 1:obj.Nvar
    fieldId = obj.varFieldIndex(n);
    fphys = obj.limiter.matLimit( fphys, fieldId );
end

end