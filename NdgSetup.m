%> @brief Set up the NDG-FEM environment.
%
%> All the module paths are added to the search path and the mex
%> extensions are compiled with the requested number of OpenMP
%> threads. The setup is anchored to the repository root, so it can
%> be invoked from any working directory; use NdgClear to undo it.
%>
%> \ingroup Framework
function NdgSetup( varargin )
% NdgSetup Set up the NDG-FEM environment.
%
%   NdgSetup            add paths and compile all mex files (4 OpenMP threads)
%   NdgSetup(nThreads)  add paths and compile with the given OpenMP threads
%
%   The setup is anchored to the repository root, so it can be invoked from
%   any working directory. Use NdgClear to remove the paths and mex files.

if ( nargin == 0 )
    nThreads = 4;
else
    nThreads = varargin{1};
end

rootPath = fileparts( mfilename('fullpath') );

fprintf('\n----------------------------------------------------------\n')
fprintf('%s:: Setup environment path.\n', mfilename);

% make the root-level helper scripts reachable
addpath( rootPath );

% core framework modules
coreModules = {'NdgCell', 'NdgMesh', 'NdgEdge', 'NdgPhys', 'NdgLimiter', 'Utilities'};
for i = 1:numel(coreModules)
    addpath( genpath( fullfile(rootPath, coreModules{i}) ) );
end

% application modules, skipping pure data/output folders (mesh, result, ...)
addpath( localGenpath( fullfile(rootPath, 'Application') ) );

fprintf('\n----------------------------------------------------------\n')
fprintf('%s:: Compile mex files.\n', mfilename);
NdgConfigure(nThreads);

% mex output folder of the third-party libraries, created by NdgConfigure
addpath( fullfile(rootPath, 'lib') );

fprintf('\n----------------------------------------------------------\n')
fprintf('%s:: Finish all the setup process.\n\n', mfilename);
end

function p = localGenpath( folder )
%LOCALGENPATH genpath without the pure data/output folders, which only hold
% mesh files and simulation results and would pollute the MATLAB path.
excluded = {'mesh', 'result', 'fig', 'tide', 'HybridMesh', ...
    'triMesh', 'triMeshLai', 'quadMesh'};
parts = strsplit( genpath(folder), pathsep );
keep = true( size(parts) );
for k = 1:numel(parts)
    if ( isempty(parts{k}) )
        keep(k) = false;
        continue
    end
    [~, name] = fileparts( parts{k} );
    keep(k) = ~any( strcmp(name, excluded) );
end
p = strjoin( parts(keep), pathsep );
end
