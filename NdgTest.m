%> @brief Run the complete regression of the NDG-FEM repository.
%
%> This entry point runs every unit-test suite in the repository and
%> a short 1d end-to-end smoke test, and fails loudly on the first
%> failing suite. Run it from anywhere:
%>
%>     run( fullfile( <repo>, 'NdgTest.m' ) )
%>
%> The mex-dependent tests are skipped gracefully when the mex
%> binaries are not built (see NdgSetup).
% ======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
function NdgTest()

% switch to the repository root so that the relative output folders
% of the smoke test are created and removed there
repoRoot = fileparts( mfilename( 'fullpath' ) );
cwd = pwd;
cleaner = onCleanup( @() cd( cwd ) );
cd( repoRoot );
run( fullfile( repoRoot, 'NdgSetup.m' ) );

suites = { ...
    'NdgCell/UnitTest/StdCellTest.m', ...
    'NdgEdge/UnitTest/NdgEdgeTest.m', ...
    'NdgMesh/UnitTest/NdgMeshTest.m', ...
    'NdgMesh/UnitTest/NdgExtendMesh3dTest.m', ...
    'Utilities/MeshUtility/UnitTest', ...
    'Application/Advection/Advection2d/UnitTest', ...
    'NdgLimiter/UnitTest', ...
    'Application/SWE/ExactSolution/UnitTest', ...
    'Application/SWE/SWE1d/UnitTest', ...
    'Application/SWE/SWE2d/UnitTest' };

total = 0;
for i = 1:numel( suites )
    r = runtests( suites{i} );
    passed = sum( [r.Passed] );
    failed = sum( [r.Failed] );
    total = total + passed;
    fprintf( 'RESULT %s: passed=%d failed=%d incomplete=%d\n', ...
        suites{i}, passed, failed, sum( [r.Incomplete] ) );
    if ( failed > 0 )
        error( 'NdgTest:SuiteFailed', ...
            'The suite %s has %d failing tests.', suites{i}, failed );
    end
end

% 1d end-to-end smoke test of the advection solver
tmp = tempname;
mkdir( tmp );
cd( tmp );
smoke = onCleanup( @() cleanSmoke( repoRoot, tmp ) );
adv = ShockUniformFlow1d( 2, 8 );
adv.matSolve();
f = adv.fphys{1}(:,:,1);
fprintf( 'RESULT 1d smoke: NaN=%d rho=[%.4f %.4f]\n', ...
    sum( isnan( f(:) ) ), min( f(:) ), max( f(:) ) );
if ( any( isnan( f(:) ) ) )
    error( 'NdgTest:SmokeFailed', ...
        'The 1d smoke test produced NaN.' );
end

fprintf( 'RESULT ALL: total passed=%d\n', total );
end

function cleanSmoke( repoRoot, tmp )
% remove the smoke-test folder from outside of it
cd( repoRoot );
rmdir( tmp, 's' );
end
