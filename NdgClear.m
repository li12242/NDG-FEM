%> @brief Remove the NDG-FEM paths and delete all compiled mex files.
%
%> The removal is anchored to the repository root, so it can be
%> invoked from any working directory.
%>
%> \ingroup Framework
function NdgClear
% NdgClear Remove the NDG-FEM paths and delete all compiled mex files.
%
%   The removal is anchored to the repository root, so it can be invoked
%   from any working directory.

rootPath = fileparts( mfilename('fullpath') );

fprintf('\n----------------------------------------------------------\n')
fprintf('%s:: Clear environment path.\n', mfilename);

modules = {'NdgCell', 'NdgMesh', 'NdgEdge', 'NdgPhys', 'NdgLimiter', ...
    'Utilities', 'Application', 'lib'};
for i = 1:numel(modules)
    rmpath( genpath( fullfile(rootPath, modules{i}) ) );
end
rmpath( rootPath );

fprintf('\n----------------------------------------------------------\n')
fprintf('%s:: Clear mex files.\n', mfilename);
NdgConfigure('-clear');

fprintf('\n----------------------------------------------------------\n')
fprintf('%s:: Finish all the clearing process.\n\n', mfilename);
end
