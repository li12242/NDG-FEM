%> @brief Run the quick regression of the NDG-FEM core framework.
%
%> This entry point runs every unit-test suite of the core framework
%> (standard cells, meshes, edges, limiters, the advection weak
%> form and the mesh utilities) and fails loudly on the first
%> failing suite. It skips the SWE application layer, which needs
%> the SWE-specific mex extensions, so it completes in a fraction
%> of the time of the full regression (see NdgTest). Run it from
%> anywhere:
%>
%>     run( fullfile( <repo>, 'NdgQuickTest.m' ) )
%>
%> The repository pre-push hook runs this entry point before every
%> push; use "git push --no-verify" to bypass it.
% ======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
function NdgQuickTest()

repoRoot = fileparts( mfilename( 'fullpath' ) );
run( fullfile( repoRoot, 'NdgSetup.m' ) );

suites = { ...
    'NdgCell/UnitTest/StdCellTest.m', ...
    'NdgEdge/UnitTest/NdgEdgeTest.m', ...
    'NdgMesh/UnitTest/NdgMeshTest.m', ...
    'NdgMesh/UnitTest/NdgExtendMesh3dTest.m', ...
    'Utilities/MeshUtility/UnitTest', ...
    'Application/Advection/Advection2d/UnitTest', ...
    'NdgLimiter/UnitTest' };

total = 0;
for i = 1:numel( suites )
    r = runtests( suites{i} );
    passed = sum( [r.Passed] );
    failed = sum( [r.Failed] );
    total = total + passed;
    fprintf( 'RESULT %s: passed=%d failed=%d incomplete=%d\n', ...
        suites{i}, passed, failed, sum( [r.Incomplete] ) );
    if ( failed > 0 )
        error( 'NdgQuickTest:SuiteFailed', ...
            'The suite %s has %d failing tests.', suites{i}, failed );
    end
end

fprintf( 'RESULT QUICK: total passed=%d\n', total );
end
