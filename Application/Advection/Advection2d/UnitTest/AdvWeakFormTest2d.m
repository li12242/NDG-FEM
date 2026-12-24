%======================================================================
%> @brief Unit tests for the 2d quadrature-free advection solvers.
%>
%> The tests lock in the mesh-layout (eidM/eidP) invariants of the
%> quadrature-free solvers and the weak-form fixes:
%> 1. the eidM/eidP face nodes must follow the Fmask row order used by
%>    LIFT, Js, nx and ny;
%> 2. the trace nodes of paired interior faces must coincide;
%> 3. the Clamped boundary must take the exterior field from fext;
%> 4. the weak form must reproduce the strong-form right-hand side;
%> 5. an end-to-end run of the rotation benchmark must stay bounded.
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
classdef AdvWeakFormTest2d < matlab.unittest.TestCase

    properties
        %> benchmark solver (strong form, quadrature free, bump initial)
        solver
        %> relative tolerance for the strong/weak comparison
        tol = 1e-10
    end

    methods (TestMethodSetup)
        function buildSolver(testCase)
            %> the benchmark constructor creates its output file in the
            %> current directory, so build it inside a temporary folder
            testCase.solver = buildInTempFolder( @() AdvRotationUniformMesh2d( ...
                2, 8, enumStdCell.Tri ) );
        end
    end

    methods (Test)
        function testEdgeNodeLayoutMatchesFmask(testCase)
            %> eidM must be assembled in the Fmask node order, since
            %> LIFT, Js, nx and ny are laid out along the Fmask order.
            mesh = testCase.solver.meshUnion(1);
            expected = mesh.cell.Fmask(:) + (0:mesh.K-1)*mesh.cell.Np;
            testCase.verifyEqual( mesh.eidM, expected, ...
                'eidM must follow the Fmask node order' );
        end

        function testEdgePairNodesCoincide(testCase)
            %> the trace nodes of paired interior faces must coincide
            %> geometrically (the eidP nodes are the same points as
            %> the eidM nodes, only reordered per face).
            mesh = testCase.solver.meshUnion(1);
            inner = mesh.eidtype == int8( enumBoundaryCondition.Inner );
            xm = mesh.x( mesh.eidM ); ym = mesh.y( mesh.eidM );
            xp = mesh.x( mesh.eidP ); yp = mesh.y( mesh.eidP );
            dist = max( abs( xm(inner) - xp(inner) ), ...
                abs( ym(inner) - yp(inner) ) );
            testCase.verifyLessThan( max(dist), 1e-12, ...
                'paired interior face nodes must coincide' );
        end

        function testClampedSurfaceValueUsesExternalField(testCase)
            %> the Clamped boundary must take the exterior trace from
            %> the external field (edge layout), not zero.
            adv = testCase.solver;
            mesh = adv.meshUnion(1);
            edge = mesh.BoundaryEdge;
            fext = ones( edge.Nfp, edge.Ne, 3 );
            fphys = adv.fphys{1};
            Npk = mesh.cell.Np * mesh.K;

            [ fm, fp ] = adv.matEvaluateSurfaceValue( mesh, fphys, fext );

            %> the interior trace is the field at the eidM nodes
            for fld = 1:3
                testCase.verifyEqual( fm(:,:,fld), ...
                    fphys( mesh.eidM + (fld-1)*Npk ), ...
                    'fm must be the eidM trace' );
            end

            %> the Clamped trace is the external field (all ones)
            clamped = mesh.eidtype == int8( enumBoundaryCondition.Clamped );
            testCase.verifyGreaterThan( sum(clamped(:)), 0, ...
                'the benchmark mesh must have Clamped faces' );
            for fld = 1:3
                f = fp(:,:,fld);
                testCase.verifyEqual( f(clamped), ones(nnz(clamped),1), ...
                    'the Clamped trace must be fext' );
            end

            %> the interior trace stays the neighbour value (eidP)
            inner = mesh.eidtype == int8( enumBoundaryCondition.Inner );
            f1 = fp(:,:,1);
            testCase.verifyEqual( f1(inner), fphys( mesh.eidP(inner) ), ...
                'the interior trace must stay the eidP value' );
        end

        function testConstFlowClampedSurfaceValueUsesExternalField(testCase)
            %> the constant-flow solvers must mirror the variable-flow
            %> ones: the Clamped faces take the exterior trace from the
            %> external field, on both the mesh-based (weak-form) and
            %> the edge-based (strong-form) paths.
            adv = buildInTempFolder( @() ConstAdvSinUniformMesh2d( ...
                2, 4, enumStdCell.Tri ) );
            mesh = adv.meshUnion(1);
            edge = mesh.BoundaryEdge;
            fphys = adv.fphys{1};
            fext = ones( edge.Nfp, edge.Ne );

            %> mesh-based path
            [~, fp] = adv.matEvaluateSurfaceValue( mesh, fphys, fext );
            clamped = mesh.eidtype == int8( enumBoundaryCondition.Clamped );
            testCase.verifyGreaterThan( sum(clamped(:)), 0, ...
                'the benchmark mesh must have Clamped faces' );
            testCase.verifyEqual( fp(clamped), ones(nnz(clamped), 1), ...
                'the Clamped trace must be fext' );
            inner = mesh.eidtype == int8( enumBoundaryCondition.Inner );
            testCase.verifyEqual( fp(inner), fphys( mesh.eidP(inner) ), ...
                'the interior trace must stay the eidP value' );

            %> edge-based path
            fM = zeros( edge.Nfp, edge.Ne );
            fP = zeros( edge.Nfp, edge.Ne );
            [~, fP] = adv.matImposeBoundaryCondition( edge, edge.nx, ...
                edge.ny, fM, fP, fext );
            ind = edge.ftype == enumBoundaryCondition.Clamped;
            testCase.verifyEqual( fP(:, ind), fext(:, ind), ...
                'the edge-based Clamped trace must be fext' );
        end

        function testStrongWeakFormsAgree(testCase)
            %> for a linear advection with the exact divergence-free
            %> velocity field the weak form must reproduce the strong
            %> form right-hand side up to round-off.
            adv = testCase.solver;
            fphys = adv.fphys;

            strong = adv.advectionSolver;
            strong.evaluateAdvectionRHS( fphys );
            frhsStrong = adv.frhs{1};

            weak = NdgQuadFreeWeakFormAdvSolver2d( adv );
            weak.evaluateAdvectionRHS( fphys );
            frhsWeak = adv.frhs{1};

            scale = max( abs( frhsStrong(:) ) );
            testCase.verifyLessThan( max( abs( frhsStrong(:) ...
                - frhsWeak(:) ) ), testCase.tol*max(scale, 1), ...
                'the weak form must reproduce the strong form' );
        end

        function testOutputFileIsCreatedLazily(testCase)
            %> building the benchmark must not touch the output file;
            %> it is created only when the temporal integration starts.
            cwd = pwd;
            tmp = tempname;
            mkdir( tmp );
            cd( tmp );
            cleaner = onCleanup( @() cleanUpFolder(cwd, tmp) );
            
            adv = AdvRotationShockUniformMesh2d( 2, 8, enumStdCell.Tri );
            testCase.verifyEqual( numel( dir('**/*.nc') ), 0, ...
                'constructing the benchmark must not create a NetCDF file' );
            testCase.verifyTrue( isempty( adv.outputFile ), ...
                'the output object must stay empty before the solve' );
            
            adv.matSolve();
            files = dir('**/*.nc');
            testCase.verifyEqual( numel( files ), 1, ...
                'solving must create exactly one NetCDF file' );
            testCase.verifyEqual( numel( files ), ...
                numel( adv.outputFile ), ...
                'one output file per mesh' );
        end
        
        %> re-running a case over an existing output folder must warn
        %> by default, refuse with outputOverwrite=false and stay
        %> silent with outputOverwrite=true
        function testOverwriteGuardForExistingOutput(testCase)
            cwd = pwd;
            tmp = tempname;
            mkdir( tmp );
            cd( tmp );
            cleaner = onCleanup( @() cleanUpFolder(cwd, tmp) );

            %> the first run creates the output folder
            adv = AdvRotationShockUniformMesh2d( 2, 8, enumStdCell.Tri );
            adv.matSolve();

            %> the default second run warns but overwrites
            adv = AdvRotationShockUniformMesh2d( 2, 8, enumStdCell.Tri );
            testCase.verifyWarning( @() adv.matSolve(), ...
                'NdgPhysMat:OutputExists', ...
                'over an existing output folder must warn by default' );

            %> the guard must protect the folder when asked to
            adv = AdvRotationShockUniformMesh2d( 2, 8, enumStdCell.Tri );
            adv.addOption( 'outputOverwrite', false );
            testCase.verifyError( @() adv.matSolve(), ...
                'NdgPhysMat:OutputExists', ...
                'outputOverwrite=false must refuse to run' );

            %> the opt-in overwrite stays silent
            adv = AdvRotationShockUniformMesh2d( 2, 8, enumStdCell.Tri );
            adv.addOption( 'outputOverwrite', true );
            testCase.verifyWarningFree( @() adv.matSolve(), ...
                'outputOverwrite=true must not warn' );
        end
        
        function testRotationShockEndToEnd(testCase)
            %> the default weak-form rotation benchmark must complete
            %> without NaN, keep the density bounded and keep the
            %> (non-advected) velocity field at its initial value.
            [f, J, mass0, vel0] = runShockInTempFolder();
            testCase.verifyEqual( sum( isnan( f(:) ) ), 0, ...
                'the run must complete without NaN' );
            testCase.verifyLessThan( max( f(:,:,1), [], 'all' ), 1.2, ...
                'the density must stay bounded above' );
            testCase.verifyGreaterThan( min( f(:,:,1), [], 'all' ), ...
                -0.2, 'the density must stay bounded below' );
            testCase.verifyLessThan( max( abs( f(:,:,2:3) - vel0 ), ...
                [], 'all' ), 1e-12, ...
                'the velocity field must not be advected' );

            mass1 = sum( f(:,:,1).*J, 'all' );
            testCase.verifyLessThan( abs( mass1/mass0 - 1 ), 0.35, ...
                'the total mass error must stay bounded' );
        end
    end
end

%======================================================================
%> @brief Build a solver inside a temporary working directory.
%> 
%> The benchmark constructor creates its NetCDF output file in the
%> current directory, and the output writer later re-reads it through
%> a relative path, so both the construction and the solve must share
%> the same working directory.
%======================================================================
function built = buildInTempFolder( fcn )
cwd = pwd;
tmp = tempname;
mkdir( tmp );
cd( tmp );
cleaner = onCleanup( @() cleanUpFolder(cwd, tmp) );
built = fcn();
end

function [f, J, mass0, vel0] = runShockInTempFolder()
cwd = pwd;
tmp = tempname;
mkdir( tmp );
cd( tmp );
cleaner = onCleanup( @() cleanUpFolder(cwd, tmp) );
adv = AdvRotationShockUniformMesh2d( 2, 8, enumStdCell.Tri );
mesh = adv.meshUnion(1);
mass0 = sum( adv.fphys{1}(:,:,1).*mesh.J, 'all' );
vel0 = adv.fphys{1}(:,:,2:3);
adv.matSolve();
f = adv.fphys{1};
J = mesh.J;
end

function cleanUpFolder( cwd, tmp )
cd( cwd );
rmdir( tmp, 's' );
end
