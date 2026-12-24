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
%> The limiters and the mesh averaging ship pure-MATLAB fallbacks
%> alongside the compiled mex extensions, so the suite runs on
%> installations with and without the mex builds; when the binaries
%> are present they take precedence.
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
            limiter = NdgVertLimiter2d( testCase.mesh2d );
            mesh = testCase.mesh2d;
            f = 0.75 * ones( mesh.cell.Np, mesh.K, 1 );
            out = limiter.matLimit( {f}, 1 );
            testCase.verifyEqual( out{1}, f, 'AbsTol', testCase.tol, ...
                'a constant field must pass unchanged' );
        end

        function testVertLimiter2dPreservesAveragesAndBounds(testCase)
            limiter = NdgVertLimiter2d( testCase.mesh2d );
            testCase.verifyAveragesAndBounds( limiter );
        end

        function testBJ2dKeepsConstantField(testCase)
            limiter = NdgBJ2d( testCase.mesh2d );
            mesh = testCase.mesh2d;
            f = 0.75 * ones( mesh.cell.Np, mesh.K, 1 );
            out = limiter.matLimit( {f}, 1 );
            testCase.verifyEqual( out{1}, f, 'AbsTol', testCase.tol, ...
                'a constant field must pass unchanged' );
        end

        function testBJ2dPreservesAveragesAndBounds(testCase)
            limiter = NdgBJ2d( testCase.mesh2d );
            testCase.verifyAveragesAndBounds( limiter );
        end

        function testBJ2dLimitsEveryMeshOfTheUnion(testCase)
            %> A union of two meshes with disjoint vertex numberings:
            %> both must be limited. This locks the loop bound of the
            %> multi-mesh sweep ("for m = 1:obj.Nmesh" — an earlier
            %> version iterated "for m = obj.Nmesh" and silently
            %> skipped every mesh but the last one).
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
        function testBJ2dRecoversGreenGaussGradient(testCase)
            %> The troubled cells are rebuilt from their cell mean
            %> plus a scaled GREEN-GAUSS gradient; an earlier release
            %> accumulated the y-contribution of every boundary
            %> segment into gx by mistake, which left the y-gradient
            %> identically zero.
            mesh = testCase.mesh2d;
            limiter = NdgBJ2d( mesh );
            %> a y-ramp with a spike on the first node of every face
            %> makes every cell troubled, so every cell is rebuilt
            %> from its Green-Gauss gradient
            f = mesh.y;
            vn = mesh.cell.Fmask( 1, : );
            f( vn, : ) = f( vn, : ) + 1;
            out = limiter.matLimit( {f}, 1 );
            fo = out{1};
            ws = limiter.ws{1};
            fmask = mesh.cell.Fmask;
            Nfp = size( fmask, 1 );
            Nv = size( mesh.EToV, 1 );
            for k = 1:mesh.K
                %> independent Green-Gauss gradient of the field
                gx = 0; gy = 0; sk = 0;
                for fd = 1:Nv
                    v1 = fmask( 1, fd );
                    v2 = fmask( 1, mod( fd, Nv ) + 1 );
                    dx = mesh.x( v2, k ) - mesh.x( v1, k );
                    dy = mesh.y( v2, k ) - mesh.y( v1, k );
                    j = sqrt( dx^2 + dy^2 )/2;
                    for n = 1:Nfp
                        sk = sk + 1;
                        w = ws( sk );
                        gx = gx + w*j*dy*f( fmask( n, fd ), k );
                        gy = gy - w*j*dx*f( fmask( n, fd ), k );
                    end
                end
                gx = gx/mesh.LAV( k );
                gy = gy/mesh.LAV( k );
                gg = hypot( gx, gy );
                if gg < 1e-8
                    continue; %> degenerate gradient, nothing to check
                end
                %> least-squares fit of the rebuilt field
                A = [mesh.x( :, k ), mesh.y( :, k ), ...
                    ones( mesh.cell.Np, 1 )];
                c = A \ fo( :, k );
                cg = hypot( c( 1 ), c( 2 ) );
                if cg > 1e-8
                    cosdir = ( c( 1 )*gx + c( 2 )*gy )/( cg*gg );
                    testCase.verifyGreaterThan( cosdir, 0.99, ...
                        'the rebuilt slope must point along the gradient' );
                else
                    %> fully clipped cell: the rebuild collapses to
                    %> the cell mean
                    cvar = mesh.GetMeshAverageValue( f );
                    testCase.verifyLessThan( ...
                        max( abs( fo( :, k ) - cvar( k ) ) ), 1e-10, ...
                        'a fully clipped cell must collapse to its mean' );
                end
            end
        end
    end

    methods (Access = protected)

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
