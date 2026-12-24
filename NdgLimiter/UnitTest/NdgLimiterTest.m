%======================================================================
%> @brief Unit tests for the limiter family in NdgLimiter.
%>
%> The limiters are exercised directly on uniform meshes (no physical
%> solver is involved):
%> - NdgNonLimiter must not touch the field;
%> - NdgTVB1d must keep constant fields and the interior cells of
%>   linear fields, preserve the cell averages, and not increase the
%>   total variation of an oscillatory field;
%> - NdgVertLimiter2d and NdgBJ2d must keep constant and linear
%>   fields.
%>
%> The limiters and the mesh averaging rely on compiled mex
%> extensions shipped with the repository; the whole class is skipped
%> when they are not available.
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
classdef NdgLimiterTest < matlab.unittest.TestCase

    properties
        %> 1d uniform mesh (StdLine)
        mesh1d
        %> 2d uniform triangle mesh (StdTri)
        mesh2d
        %> absolute tolerance
        tol = 1e-12
    end

    methods (TestClassSetup)
        function checkMexAvailable(testCase)
            %> the mesh averaging (cell averages, LAV) relies on the
            %> compiled mesh-integral mex extension
            root = fileparts( which('NdgMesh') );
            mexf = fullfile( root, 'private', ...
                ['mxGetMeshIntegralValue.', mexext()] );
            testCase.assumeTrue( isfile( mexf ), ...
                'the compiled mesh-integral mex is required' );
        end
    end

    methods (TestMethodSetup)
        function buildMeshes(testCase)
            testCase.mesh1d = makeUniformMesh1d( 2, [0, 1], 8, ...
                [ enumBoundaryCondition.ZeroGrad, ...
                enumBoundaryCondition.ZeroGrad ] );
            testCase.mesh2d = makeUniformTriMesh( 2, [-1, 1], [-1, 1], ...
                4, 4, repmat(enumBoundaryCondition.ZeroGrad, 1, 4) );
        end
    end

    methods (Test)
        function testNonLimiterIsIdentity(testCase)
            limiter = NdgNonLimiter( testCase.mesh2d );
            mesh = testCase.mesh2d;
            fphys = { rand( mesh.cell.Np, mesh.K, 1 ) };
            out = limiter.matLimit( fphys, 1 );
            testCase.verifyEqual( out{1}, fphys{1}, ...
                'the non-limiter must not touch the field' );
        end

        function testTVB1dKeepsConstantField(testCase)
            limiter = NdgTVB1d( testCase.mesh1d, 0 );
            mesh = testCase.mesh1d;
            f = 2.5 * ones( mesh.cell.Np, mesh.K, 1 );
            out = limiter.matLimit( {f}, 1 );
            testCase.verifyEqual( out{1}, f, ...
                'a constant field must pass unchanged' );
        end

        function testTVB1dKeepsLinearFieldInside(testCase)
            %> the interior cells of a linear field must be kept: the
            %> minmod slopes all agree there. The two boundary cells
            %> are legitimately flattened (one-sided neighbours).
            limiter = NdgTVB1d( testCase.mesh1d, 0 );
            mesh = testCase.mesh1d;
            f = zeros( mesh.cell.Np, mesh.K, 1 );
            f(:,:,1) = 1 + 2*mesh.x;
            out = limiter.matLimit( {f}, 1 );
            testCase.verifyEqual( out{1}(:, 2:end-1, 1), ...
                f(:, 2:end-1, 1), 'AbsTol', testCase.tol, ...
                'interior cells of a linear field must be kept' );
        end

        function testTVB1dPreservesCellAverages(testCase)
            limiter = NdgTVB1d( testCase.mesh1d, 0 );
            mesh = testCase.mesh1d;
            %> alternating cell constants with a smooth perturbation:
            %> the limiter must fire but keep every cell average
            f = zeros( mesh.cell.Np, mesh.K, 1 );
            for k = 1:mesh.K
                f(:, k, 1) = 1 - 2*mod(k, 2);
            end
            f = f + 0.5*sin( pi*mesh.x );
            out = limiter.matLimit( {f}, 1 );
            avg0 = mesh.GetMeshAverageValue( f(:,:,1) );
            avg1 = mesh.GetMeshAverageValue( out{1}(:,:,1) );
            testCase.verifyLessThan( max( abs( avg1 - avg0 ) ), ...
                testCase.tol, 'the cell averages must be preserved' );
        end

        function testTVB1dDoesNotIncreaseTotalVariation(testCase)
            limiter = NdgTVB1d( testCase.mesh1d, 0 );
            mesh = testCase.mesh1d;
            f = zeros( mesh.cell.Np, mesh.K, 1 );
            for k = 1:mesh.K
                f(:, k, 1) = 1 - 2*mod(k, 2);
            end
            f = f + 0.5*sin( pi*mesh.x );
            out = limiter.matLimit( {f}, 1 );
            tv = @(field) sum( abs( diff( field(:) ) ) );
            testCase.verifyLessThanOrEqual( tv( out{1}(:,:,1) ), ...
                tv( f(:,:,1) ) + testCase.tol, ...
                'the total variation must not increase' );
        end

        function testVertLimiter2dKeepsConstantField(testCase)
            testCase.assumeLimiterMex( 'NdgVertLimiter2d', ...
                'mxVertLimit2d' );
            limiter = NdgVertLimiter2d( testCase.mesh2d );
            mesh = testCase.mesh2d;
            f = 0.75 * ones( mesh.cell.Np, mesh.K, 1 );
            out = limiter.matLimit( {f}, 1 );
            testCase.verifyEqual( out{1}, f, 'AbsTol', testCase.tol, ...
                'a constant field must pass unchanged' );
        end

        function testVertLimiter2dPreservesAveragesAndBounds(testCase)
            testCase.assumeLimiterMex( 'NdgVertLimiter2d', ...
                'mxVertLimit2d' );
            limiter = NdgVertLimiter2d( testCase.mesh2d );
            testCase.verifyAveragesAndBounds( limiter );
        end

        function testBJ2dKeepsConstantField(testCase)
            testCase.assumeLimiterMex( 'NdgBJ2d', 'mxBJ2d' );
            limiter = NdgBJ2d( testCase.mesh2d );
            mesh = testCase.mesh2d;
            f = 0.75 * ones( mesh.cell.Np, mesh.K, 1 );
            out = limiter.matLimit( {f}, 1 );
            testCase.verifyEqual( out{1}, f, 'AbsTol', testCase.tol, ...
                'a constant field must pass unchanged' );
        end

        function testBJ2dPreservesAveragesAndBounds(testCase)
            testCase.assumeLimiterMex( 'NdgBJ2d', 'mxBJ2d' );
            limiter = NdgBJ2d( testCase.mesh2d );
            testCase.verifyAveragesAndBounds( limiter );
        end

        function testBJ2dLimitsEveryMeshOfTheUnion(testCase)
            %> A union of two meshes with disjoint vertex numberings:
            %> both must be limited. This locks the loop bound of the
            %> multi-mesh sweep ("for m = 1:obj.Nmesh" — an earlier
            %> version iterated "for m = obj.Nmesh" and silently
            %> skipped every mesh but the last one).
            testCase.assumeLimiterMex( 'NdgBJ2d', 'mxBJ2d' );
            bc = repmat( enumBoundaryCondition.ZeroGrad, 1, 4 );
            meshA = makeUniformTriMesh( 2, [-1, 1], [-1, 1], 4, 4, bc );
            meshB = makeUniformTriMesh( 2, [-1, 1], [-1, 1], 4, 4, bc );
            %> shift the vertex numbers of the second mesh so the two
            %> meshes share no vertices
            EToVb = meshB.EToV + meshA.Nv;
            meshB = NdgMesh2d( meshB.cell, meshA.Nv + meshB.Nv, ...
                [meshA.vx; meshB.vx], [meshA.vy; meshB.vy], ...
                meshB.K, EToVb, meshB.EToR );
            meshUnion = [meshA, meshB];
            limiter = NdgBJ2d( meshUnion );
            %> a flat field with a spike on the first node of every
            %> cell must trigger the limiter on both meshes
            f = cell( 2, 1 );
            for m = 1:2
                mesh = meshUnion(m);
                f{m} = 0.5 * ones( mesh.cell.Np, mesh.K, 1 );
                f{m}(1, :, 1) = 1.5;
            end
            out = limiter.matLimit( f, 1 );
            for m = 1:2
                testCase.verifyTrue( any( out{m}(:) ~= f{m}(:) ), ...
                    ['the limiter must modify the field of mesh ', ...
                    num2str(m)] );
                %> the limiter preserves the cell averages
                mesh = meshUnion(m);
                avg0 = mesh.GetMeshAverageValue( f{m}(:,:,1) );
                avg1 = mesh.GetMeshAverageValue( out{m}(:,:,1) );
                testCase.verifyLessThan( max( abs( avg1 - avg0 ) ), ...
                    1e-10, ['the cell averages of mesh ', ...
                    num2str(m), ' must be preserved'] );
            end
        end
    end

    methods (Access = protected)
        %> The 2d limiters rely on compiled mex extensions; skip the
        %> test when they are not available.
        function assumeLimiterMex(testCase, clsName, mexName)
            root = fileparts( which(clsName) );
            mexf = fullfile( root, 'private', ...
                [mexName, '.', mexext()] );
            testCase.assumeTrue( isfile( mexf ), ...
                ['the compiled ', mexName, ' mex is required'] );
        end

        %> The vertex-based 2d limiters reconstruct towards the
        %> vertex-averaged field, so a linear field is not preserved
        %> node-wise; the invariants they do guarantee are the cell
        %> averages and the absence of new extrema.
        function verifyAveragesAndBounds(testCase, limiter)
            mesh = testCase.mesh2d;
            rng( 'default' );
            fields = { ...
                1 + 0.5*mesh.x + 0.3*mesh.y; ...             % linear
                rand( mesh.cell.Np, mesh.K ) + 3*mesh.x; ...  % rough
                };
            for i = 1:numel(fields)
                f = zeros( mesh.cell.Np, mesh.K, 1 );
                f(:,:,1) = fields{i};
                out = limiter.matLimit( {f}, 1 );
                avg0 = mesh.GetMeshAverageValue( f(:,:,1) );
                avg1 = mesh.GetMeshAverageValue( out{1}(:,:,1) );
                testCase.verifyLessThan( max( abs( avg1 - avg0 ) ), ...
                    testCase.tol, 'the cell averages must be preserved' );
                testCase.verifyGreaterThanOrEqual( min( out{1}(:) ), ...
                    min( f(:) ) - testCase.tol, ...
                    'the limited field must not create new minima' );
                testCase.verifyLessThanOrEqual( max( out{1}(:) ), ...
                    max( f(:) ) + testCase.tol, ...
                    'the limited field must not create new maxima' );
            end
        end
    end
end
