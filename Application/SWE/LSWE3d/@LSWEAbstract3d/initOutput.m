function initOutput( obj, mesh2d, mesh3d )
%INITOUTPUT Initialize the coupled 2-D and 3-D output files
%   Detailed explanation goes here

obj.outputFile = LSWEOutput3d( obj.casename, obj.Nfield2d, obj.outputTimeInterval );
obj.outputFile.initFromMesh( mesh2d, mesh3d );

end
