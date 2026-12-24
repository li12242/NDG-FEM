%> @brief Write the current 2-D and 3-D solutions to the output file.
%>
%> The results of every mesh union are passed to the LSWEOutput3d
%> object, which honors its output time interval.
%>
%> \ingroup SWE
function matUpdateOutputResult( obj, time, fphys2d, fphys3d )
%MATUPDATEOUTPUTRESULT Store the current 2-D and 3-D results
%   Detailed explanation goes here

for m = obj.Nmesh
    obj.outputFile.outputResult( time, fphys2d{m}, fphys3d{m} )
end

end

