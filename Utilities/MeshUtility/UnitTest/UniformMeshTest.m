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

        function testThreeMeshUnionConnections(testCase)
            %> The connection routine must merge the connections
            %> across a union of more than two meshes: mesh B borders
            %> both A (to the west) and C (to the north), so after
            %> connecting the union every mesh must keep both links.
            %> The meshes share a global vertex numbering, which is
            %> what the connection matching is based on.
            testCase.assumeTrue( strcmp( testCase.factoryName, 'tri' ), ...
                'only the triangular generator is tested here' );
            mesh = buildLMeshUnion();
            for m = 1:3
                mesh(m).ConnectMeshUnion( m, mesh );
            end
            %> the shared borders must carry cross-mesh connections
            testCase.verifyGreaterThanOrEqual( ...
                sum( mesh(1).EToM(:) == 2 ), 2, 'A must connect to B' );
            testCase.verifyGreaterThanOrEqual( ...
                sum( mesh(2).EToM(:) == 1 ), 2, 'B must connect to A' );
            testCase.verifyGreaterThanOrEqual( ...
                sum( mesh(2).EToM(:) == 3 ), 2, 'B must connect to C' );
            testCase.verifyGreaterThanOrEqual( ...
                sum( mesh(3).EToM(:) == 2 ), 2, 'C must connect to B' );
            %> the number of cross links must be symmetric
            testCase.verifyEqual( sum( mesh(1).EToM(:) == 2 ), ...
                sum( mesh(2).EToM(:) == 1 ), ...
                'the A-B links must be symmetric' );
            testCase.verifyEqual( sum( mesh(2).EToM(:) == 3 ), ...
                sum( mesh(3).EToM(:) == 2 ), ...
                'the B-C links must be symmetric' );
            %> A and C only meet at a single vertex, so no A-C links
            testCase.verifyEqual( sum( mesh(1).EToM(:) == 3 ), 0, ...
                'A must not connect to C' );
            testCase.verifyEqual( sum( mesh(3).EToM(:) == 1 ), 0, ...
                'C must not connect to A' );
            %> every A-B link must lie on the shared border x = 0
            [iF, iK] = find( mesh(1).EToM == 2 );
            for ii = 1:numel( iF )
                vIds = mesh(1).cell.FToV( :, iF(ii) );
                xFace = mesh(1).vx( mesh(1).EToV( vIds, iK(ii) ) );
                testCase.verifyLessThan( max( abs( xFace ) ), 1e-12, ...
                    'A-B faces must lie on the shared border' );
            end
            %> every B-C link must lie on the shared border y = 1
            [iF, iK] = find( mesh(2).EToM == 3 );
            for ii = 1:numel( iF )
                vIds = mesh(2).cell.FToV( :, iF(ii) );
                yFace = mesh(2).vy( mesh(2).EToV( vIds, iK(ii) ) );
                testCase.verifyLessThan( max( abs( yFace - 1 ) ), 1e-12, ...
                    'B-C faces must lie on the shared border' );
            end
        end

        function testAssembleUnionDisjointKeepsMeshesDisconnected(testCase)
            %> The disjoint mode renumbers the vertices of every mesh
            %> into disjoint global ranges, so two physically
            %> overlapping copies must NOT connect to each other: a
            %> mistaken numbering overlap would silently weld them.
            meshA = testCase.plain;
            meshB = testCase.plain;  % physically identical copy
            isQuad = contains( testCase.factoryName, 'Quad' );
            if isQuad
                [~, bcA] = makeUniformQuadMesh( 1, testCase.xlim, ...
                    testCase.ylim, testCase.Mx, testCase.My, ...
                    testCase.bcType );
            else
                [~, bcA] = makeUniformTriMesh( 1, testCase.xlim, ...
                    testCase.ylim, testCase.Mx, testCase.My, ...
                    testCase.bcType );
            end
            BCToV = { bcA, bcA };  % both meshes are the same grid
            union = NdgMesh2d.assembleUnion( {meshA, meshB}, BCToV );

            %> the vertex ranges must be disjoint: mesh 2 starts
            %> right after the vertices of mesh 1
            testCase.verifyEqual( min( union(2).EToV(:) ), ...
                meshA.Nv + 1, 'the vertex ranges must not overlap' );
            testCase.verifyEqual( union(2).Nv, meshA.Nv + meshB.Nv, ...
                'the vertex space must hold both meshes' );
            testCase.verifyEqual( union(2).vx, [meshA.vx; meshB.vx], ...
                'AbsTol', 1e-12, 'the coordinates must stack' );

            %> despite the identical geometry, no face of either
            %> mesh may connect across the meshes
            testCase.verifyEqual( sum( union(1).EToM(:) == 2 ), 0, ...
                'mesh 1 must not connect to mesh 2' );
            testCase.verifyEqual( sum( union(2).EToM(:) == 1 ), 0, ...
                'mesh 2 must not connect to mesh 1' );

            %> every mesh must still finish its own edges, with the
            %> boundary types carried over from the local pairs
            for m = 1:2
                testCase.verifyGreaterThan( union(m).BoundaryEdge.Ne, 0, ...
                    'the boundary edges must be built' );
                testCase.verifyEqual( double( union(m).BoundaryEdge.ftype ), ...
                    double( meshA.BoundaryEdge.ftype ), ...
                    'the renumbered boundary pairs must keep their type' );
            end
        end

        function testAssembleUnionGuards(testCase)
            %> the union factory must reject the wrong arguments
            %> loudly (unknown mode, non-cell mesh list, and a shared
            %> mode with inconsistent vertex spaces)
            meshA = testCase.plain;
            bc = repmat( enumBoundaryCondition.ZeroGrad, 1, 4 );
            [ ~, BCToV ] = makeUniformTriMesh( 1, [0, 1], [0, 1], 2, 2, bc );

            testCase.verifyError( @() NdgMesh2d.assembleUnion( ...
                {meshA}, BCToV, 'nested' ), 'NdgMesh2d:UnknownUnionMode' );
            testCase.verifyError( @() NdgMesh2d.assembleUnion( ...
                meshA, BCToV ), 'NdgMesh2d:NotACellArray' );
            %> the disjoint mode needs one local pair array per mesh
            testCase.verifyError( @() NdgMesh2d.assembleUnion( ...
                {meshA, testCase.plain}, BCToV ), ...
                'NdgMesh2d:WrongBCToVLayout' );

            %> the shared mode requires every mesh to carry the same
            %> global vertex space: same vertex count, but different
            %> coordinates, must be rejected
            meshB = makeUniformTriMesh( 1, [-1, 1], [0, 2], 2, 2, bc );
            testCase.verifyError( @() NdgMesh2d.assembleUnion( ...
                {meshA, meshB}, BCToV, 'shared' ), ...
                'NdgMesh2d:InconsistentVertexSpace' );
        end
    end
end

function mesh = buildLMeshUnion()
%> Build three 2x2-triangle meshes that share a global vertex
%> numbering: A spans [-2,0]x[0,1], B spans [0,1]x[0,1] (sharing
%> the border x=0 with A) and C spans [0,1]x[1,2] (sharing the
%> border y=1 with B). Each cell (p1,p2,p3,p4) is split into the
%> lower triangle [p1,p2,p4] and the upper triangle [p1,p4,p3].
% global vertex coordinates (1..21)
vx = [ -2 -1 0 -2 -1 0 -2 -1 0 .5 1 .5 1 .5 1 0 .5 1 0 .5 1 ];
vy = [ 0 0 0 .5 .5 .5 1 1 1 0 0 .5 .5 1 1 1.5 1.5 1.5 2 2 2 ];
% per-mesh element connectivity, two triangles per cell
EToVa = [ 1 1 2 2 4 4 5 5; 2 5 3 6 5 8 6 9; 5 4 6 5 8 7 9 8 ];
EToVb = [ 3 3 10 10 6 6 12 12; 10 12 11 13 12 14 13 15; 12 6 13 12 14 9 15 14 ];
EToVc = [ 9 9 14 14 16 16 17 17; 14 17 15 18 17 20 18 21; 17 16 18 17 20 19 21 20 ];
connect = { EToVa, EToVb, EToVc };
std = getStdCell( 1, enumStdCell.Tri );
mesh = NdgMesh2d( std, numel(vx), vx, vy, 8, EToVa, ones(1,8) );
for m = 2:3
    mesh(m) = NdgMesh2d( std, numel(vx), vx, vy, 8, connect{m}, ...
        ones(1,8) );
end
end
