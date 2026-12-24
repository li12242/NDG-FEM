%> @brief Set up the NetCDF output file of the coupled 2-D/3-D solver.
%>
%> Creates the LSWEOutput3d object and initializes it from the 2-D
%> and 3-D mesh unions.
%>
%> \ingroup SWE
function initOutput( obj, mesh2d, mesh3d )
%INITOUTPUT Initialize the coupled 2-D and 3-D output files
%   Detailed explanation goes here

obj.outputFile = LSWEOutput3d( obj.casename, obj.Nfield2d, obj.outputTimeInterval );
obj.outputFile.initFromMesh( mesh2d, mesh3d );

end
