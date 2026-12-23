%======================================================================
%> @brief Unit tests for the well-balanced property of the 2d SWE.
%>
%> A lake at rest over a smooth bottom bump is an exact steady
%> solution of the shallow water equations. The pre-balanced scheme
%> (SWEPreBalanced2d) must preserve it: the discharge fields stay at
%> zero and the free surface elevation stays constant over the whole
%> simulation.
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
classdef SWEWellBalancedTest2d < matlab.unittest.TestCase

    properties
        %> test solver
        solver
        %> absolute tolerance for the discharge and surface elevation
        tol = 1e-8
    end

    properties (MethodSetupParameter)
        %> polynomial order of the mesh
        order = {1, 2}
    end

    methods (TestMethodSetup)
        function buildSolver(testCase, order)
            testCase.solver = LakeAtRestTestSolver2d( order, 4 );
        end
    end

    methods (Test)
        function testStillWaterDischarge(testCase)
            sol = testCase.solver;
            runInTempFolder( @() sol.matSolve() );
            for m = 1:sol.Nmesh
                hu = sol.fphys{m}(:,:,2);
                hv = sol.fphys{m}(:,:,3);
                testCase.verifyLessThan( max(abs(hu(:))), ...
                    testCase.tol, 'still water must stay still (hu)' );
                testCase.verifyLessThan( max(abs(hv(:))), ...
                    testCase.tol, 'still water must stay still (hv)' );
            end
        end

        function testFreeSurfacePreserved(testCase)
            sol = testCase.solver;
            runInTempFolder( @() sol.matSolve() );
            for m = 1:sol.Nmesh
                eta = sol.fphys{m}(:,:,1) + sol.fphys{m}(:,:,4);
                testCase.verifyLessThan( max(abs(eta(:) - sol.eta0)), ...
                    testCase.tol, 'the free surface elevation is preserved' );
            end
        end
    end
end

%======================================================================
%> @brief Run a function inside a temporary working directory.
%======================================================================
function runInTempFolder( fcn )
cwd = pwd;
tmp = tempname;
mkdir( tmp );
cd( tmp );
cleaner = onCleanup( @() cleanUpFolder(cwd, tmp) );
fcn();
end

function cleanUpFolder( cwd, tmp )
cd( cwd );
rmdir( tmp, 's' );
end
