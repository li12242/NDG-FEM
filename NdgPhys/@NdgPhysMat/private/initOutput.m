%> @brief Create the output object of each mesh from the options.
%> 
%> Reads the "outputTimeInterval", "outputCaseName" and
%> "outputType" options to build the NetCDF or VTK output object of
%> every mesh, and guards the existing output of a previous run
%> against a silent overwrite.
%> \ingroup NdgPhys
function [ outputObj ] = initOutput( physMat, mesh )
%INITOUTPUT Create the output object of each mesh
%   Detailed explanation goes here

if physMat.option.isKey('outputTimeInterval')
    dt = physMat.getOption( 'outputTimeInterval' );
else
    error( 'Please set the output time interval option "outputTimeInterval".' );
end

if physMat.option.isKey('outputCaseName')
    casename = physMat.getOption( 'outputCaseName' );
else
    error( 'Please set the output case name option "outputCaseName".' );
end

% guard the existing output of a previous run against the
% overwrite (see checkOverwrite)
checkOverwrite( physMat, casename );

if physMat.option.isKey('outputType')
    if ( physMat.getOption('outputType') == enumOutputFile.NetCDF )
        [ outputObj ] = initNcOutput( physMat, casename, mesh, dt );
    elseif ( physMat.getOption('outputType') == enumOutputFile.VTK )
        [ outputObj ] = initVtkOutput( physMat, casename, mesh, dt );
    elseif ( physMat.getOption('outputType') == enumOutputFile.None )
        error( ['Please set the output file type "outputType" ', ...
            'as one of the following:\nNetCDF\nVTK\n'] );
    end
else% default output type NetCDF
    [ outputObj ] = initNcOutput( physMat, casename, mesh, dt );
end

end

function checkOverwrite( physMat, casename )
% Guard against the silent loss of a previous result: the output of
% every mesh goes into the folder "<case>.<m>-<N>", and writing it
% again overwrites the previous NetCDF file (CLOBBER) and the VTK
% step files. The "outputOverwrite" option selects the behaviour:
%   - unset (default): warn and overwrite, so re-running a case
%     keeps working, but the overwrite is at least visible;
%   - true:  overwrite silently (opt-in, for scripted re-runs);
%   - false: refuse to run (protect a precious result).
for m = 1:physMat.Nmesh
    folder = [ casename, '.', num2str(m), '-', num2str(physMat.Nmesh) ];
    if isfolder( folder )
        if physMat.option.isKey('outputOverwrite')
            if ~logical( physMat.getOption('outputOverwrite') )
                error( 'NdgPhysMat:OutputExists', ...
                    ['The output folder %s already exists. Remove ', ...
                    'it, choose another outputCaseName, or set the ', ...
                    'option "outputOverwrite" to true.'], folder );
            end
        else
            warning( 'NdgPhysMat:OutputExists', ...
                ['The output folder %s already exists and its files ', ...
                'will be overwritten. Set "outputOverwrite" to true ', ...
                'to silence this warning, or to false to protect it.'], ...
                folder );
        end
    end
end
end


function [ outputObj ] = initNcOutput( physMat, casename, mesh, dt ) 
outputObj = [];
for m = 1:physMat.Nmesh
    filename = [ casename, '.', num2str(m), '-', num2str(physMat.Nmesh) ];
    outputObj = [ outputObj, NcOutput( filename, physMat.Nvar, dt ) ];
    outputObj(m).initFromMesh( mesh(m) );
end
end

function [ outputObj ] = initVtkOutput( physMat, casename, mesh, dt )
outputObj = [];

if mesh(1).type == enumMeshDim.Two
    for m = 1:physMat.Nmesh
        filename = [ casename, '.', num2str(m), '-', num2str(physMat.Nmesh) ];
        outputObj = [ outputObj, VtkOutput2d( filename, physMat.Nvar, dt ) ];
        outputObj(m).initFromMesh( mesh(m) );
    end
elseif (mesh(1).type == enumMeshDim.Three)
    for m = 1:physMat.Nmesh
        filename = [ casename, '.', num2str(m), '-', num2str(physMat.Nmesh) ];
        outputObj = [ outputObj, VtkOutput3d( filename, physMat.Nvar, dt ) ];
        outputObj(m).initFromMesh( mesh(m) );
    end
end

end

