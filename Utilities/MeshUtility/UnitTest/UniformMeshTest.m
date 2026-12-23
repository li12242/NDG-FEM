%======================================================================
%> @brief Unit tests for the uniform mesh generators in MeshUtility.
%>
%> The generators (makeUniformTriMesh, makeUniformQuadMesh and their
%> rotation variants) must produce meshes whose element-to-vertex
%> connectivity is valid, whose Jacobians are positive and sum to the
%> domain area, whose boundary edges carry the four prescribed boundary
%> condition types, and (for the rotation variants) whose vertices are
%> a rigid rotation of the uniform grid.
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
classdef UniformMeshTest < matlab.unittest.TestCase

    properties (MethodSetupParameter)
        %> name of the mesh factory under test
        factory = {'tri', 'quad', 'rotationTri', 'rotationQuad'}
    end

    properties
        %> generated mesh
        mesh
        %> plain (non-rotated) mesh for the rigid-rotation comparison
        plain
        %> name of the factory under test (stored for assumptions)
        factoryName
        %> generator parameters
        N = 2
        Mx = 4
        My = 3
        xlim = [-1, 1]
        ylim = [-0.5, 0.5]
        %> south, north, west, east boundary types
        bcType = [ enumBoundaryCondition.ZeroGrad, ...
            enumBoundaryCondition.Clamped, ...
            enumBoundaryCondition.SlipWall, ...
            enumBoundaryCondition.Flather ]
        %> rotation center and angle for the rotation variants
        xc = 0.1
        yc = -0.2
        theta = pi/7
    end

    methods (TestMethodSetup)
        function buildMesh(testCase, factory)
            p = testCase;
            testCase.factoryName = factory;
            switch factory
                case 'tri'
                    testCase.mesh = makeUniformTriMesh( p.N, p.xlim, ...
                        p.ylim, p.Mx, p.My, p.bcType );
                    testCase.plain = testCase.mesh;
                case 'quad'
                    testCase.mesh = makeUniformQuadMesh( p.N, p.xlim, ...
                        p.ylim, p.Mx, p.My, p.bcType );
                    testCase.plain = testCase.mesh;
                case 'rotationTri'
                    testCase.plain = makeUniformTriMesh( p.N, p.xlim, ...
                        p.ylim, p.Mx, p.My, p.bcType );
                    testCase.mesh = makeUniformRotationTriMesh( p.N, ...
                        p.xlim, p.ylim, p.Mx, p.My, p.bcType, ...
                        p.xc, p.yc, p.theta );
                case 'rotationQuad'
                    testCase.plain = makeUniformQuadMesh( p.N, p.xlim, ...
                        p.ylim, p.Mx, p.My, p.bcType );
                    testCase.mesh = makeUniformRotationQuadMesh( p.N, ...
                        p.xlim, p.ylim, p.Mx, p.My, p.bcType, ...
                        p.xc, p.yc, p.theta );
            end
        end
    end

    methods (Test)
        function testElementToVertexConnectivity(testCase)
            %> valid vertex indices, no repeated vertex per element,
            %> and the expected element count.
            mesh = testCase.mesh;
            nfv = size( mesh.EToV, 1 );
            testCase.verifyEqual( mesh.K, size( mesh.EToV, 2 ), ...
                'the element count must match EToV' );
            testCase.verifyTrue( all( mesh.EToV(:) >= 1 ...
                & mesh.EToV(:) <= mesh.Nv ), ...
                'vertex indices must be in range' );
            sorted = sort( mesh.EToV, 1 );
            testCase.verifyTrue( all( diff( sorted, 1, 1 ) > 0, 'all' ), ...
                'each element must have distinct vertices' );
            if nfv == 3
                expectedK = 2*testCase.Mx*testCase.My;
            else
                expectedK = testCase.Mx*testCase.My;
            end
            testCase.verifyEqual( mesh.K, expectedK, ...
                'unexpected element count' );
        end

        function testJacobianPositiveAndAreaMatchesDomain(testCase)
            %> the Jacobian must be positive everywhere and the total
            %> area must equal the domain area (rigid rotations preserve
            %> the area).
            mesh = testCase.mesh;
            testCase.verifyTrue( all( mesh.J(:) > 0 ), ...
                'the Jacobian must be positive' );
            %> the area is the mass-matrix weighted integral of J
            computed = sum( mesh.cell.M * mesh.J, 'all' );
            area = diff( testCase.xlim ) * diff( testCase.ylim );
            testCase.verifyLessThan( abs( computed - area ), 1e-10*area, ...
                'the total area must match the domain' );
        end

        function testBoundaryConditionsAssignedToSides(testCase)
            %> the boundary edges must carry the four prescribed types
            %> with the per-side counts, and all remaining faces must
            %> be interior edges.
            mesh = testCase.mesh;
            be = mesh.BoundaryEdge;
            nfv = size( mesh.EToV, 1 );
            for i = 1:4
                count = sum( be.ftype == testCase.bcType(i) );
                expected = [ testCase.Mx, testCase.Mx, ...
                    testCase.My, testCase.My ];
                testCase.verifyEqual( count, expected(i), ...
                    'wrong boundary edge count for bcType' );
            end
            expectedInner = ( nfv*mesh.K - 2*(testCase.Mx + testCase.My) )/2;
            testCase.verifyEqual( mesh.InnerEdge.Ne, expectedInner, ...
                'wrong interior edge count' );
        end

        function testVerticesOnUniformGrid(testCase)
            %> the plain generators must place every vertex on the
            %> tensor-product uniform grid.
            testCase.assumeTrue( ~startsWith( testCase.factoryName, ...
                'rotation' ), ...
                'only the plain generators are tested here' );
            mesh = testCase.mesh;
            gx = linspace( min(testCase.xlim), max(testCase.xlim), ...
                testCase.Mx + 1 );
            gy = linspace( min(testCase.ylim), max(testCase.ylim), ...
                testCase.My + 1 );
            testCase.verifyTrue( all( ismember( mesh.vx, gx ) ), ...
                'x vertices must lie on the uniform grid' );
            testCase.verifyTrue( all( ismember( mesh.vy, gy ) ), ...
                'y vertices must lie on the uniform grid' );
        end

        function testRotationMeshIsRigidRotationOfGrid(testCase)
            %> the rotation variants must rotate the plain uniform
            %> grid rigidly around the prescribed center.
            testCase.assumeTrue( startsWith( testCase.factoryName, ...
                'rotation' ), ...
                'only the rotation generators are tested here' );
            mesh = testCase.mesh;
            plain = testCase.plain;
            c = cos( testCase.theta );
            s = sin( testCase.theta );
            xr = c*( plain.vx - testCase.xc ) ...
                - s*( plain.vy - testCase.yc ) + testCase.xc;
            yr = s*( plain.vx - testCase.xc ) ...
                + c*( plain.vy - testCase.yc ) + testCase.yc;
            testCase.verifyLessThan( max( abs( mesh.vx - xr ) ), ...
                1e-12, 'x vertices must be a rigid rotation' );
            testCase.verifyLessThan( max( abs( mesh.vy - yr ) ), ...
                1e-12, 'y vertices must be a rigid rotation' );
        end
    end
end
