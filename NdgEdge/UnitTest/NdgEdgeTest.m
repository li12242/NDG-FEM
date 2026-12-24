%> ======================================================================
%> @brief Unit test for the 2d edge assembly on a mixed triangle/quad
%> mesh union read from a Gmsh file.
%>
%> The test verifies that
%>   - the two faces connected by each inner edge share the same
%>     vertices (edge connectivity),
%>   - the paired interpolation nodes on both sides of each inner and
%>     boundary edge coincide geometrically (node pairing / flip logic
%>     of assembleNodeProject).
%>
%> \ingroup NdgEdge
% ======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef NdgEdgeTest < matlab.unittest.TestCase

    properties(MethodSetupParameter)
        %> test cell orders
        order = {3, 4, 5}
    end

    properties(Constant)
        %> tolerance
        tol = 1e-9;
    end

    properties
        meshUnion
    end

    methods(TestMethodSetup)
        %> build the mixed mesh union for the current order
        function set_test_edge(test, order)
            testDir = fileparts(mfilename('fullpath'));
            mixfile = fullfile(testDir, 'mesh2d', 'MixMesh.msh');
            test.meshUnion = makeGmshFileUMeshUnion2d(order, mixfile);
        end% func
    end

    methods(Test, ParameterCombination = 'sequential')
        %> the two faces connected by each inner edge must share the
        %> same vertices
        function testEdgeConnect(test)
            mesh = test.meshUnion;
            for n1 = 1:numel(mesh)
                edge = mesh(n1).InnerEdge;
                for e = 1:edge.Ne
                    k1 = edge.FToE(1, e);
                    k2 = edge.FToE(2, e);
                    f1 = edge.FToF(1, e);
                    f2 = edge.FToF(2, e);
                    loc_v1 = mesh(n1).cell.FToV(:, f1);
                    loc_v2 = mesh(n1).cell.FToV(:, f2);
                    v1 = sort(mesh(n1).EToV(loc_v1, k1));
                    v2 = sort(mesh(n1).EToV(loc_v2, k2));
                    test.verifyEqual(v1, v2, 'AbsTol', test.tol);
                end
            end
        end

        %> the paired interpolation nodes on both sides of each inner
        %> edge must coincide geometrically
        function testInnerFaceNodeMatching(test)
            mesh = test.meshUnion;
            for n1 = 1:numel(mesh)
                edge = mesh(n1).InnerEdge;
                for e = 1:edge.Ne
                    k1 = edge.FToE(1, e);
                    k2 = edge.FToE(2, e);
                    p1 = edge.FToN1(:, e);
                    p2 = edge.FToN2(:, e);
                    test.verifyEqual(mesh(n1).x(p1, k1), ...
                        mesh(n1).x(p2, k2), 'AbsTol', test.tol);
                    test.verifyEqual(mesh(n1).y(p1, k1), ...
                        mesh(n1).y(p2, k2), 'AbsTol', test.tol);
                end
            end
        end

        %> the paired interpolation nodes on both sides of each
        %> boundary (halo) edge must coincide geometrically, including
        %> the cross-mesh faces of the mixed mesh union
        function testBoundaryFaceNodeMatching(test)
            mesh = test.meshUnion;
            for n1 = 1:numel(mesh)
                edge = mesh(n1).BoundaryEdge;
                for e = 1:edge.Ne
                    m1 = edge.FToM(1, e);
                    m2 = edge.FToM(2, e);
                    k1 = edge.FToE(1, e);
                    k2 = edge.FToE(2, e);
                    p1 = edge.FToN1(:, e);
                    p2 = edge.FToN2(:, e);
                    test.verifyEqual(mesh(m1).x(p1, k1), ...
                        mesh(m2).x(p2, k2), 'AbsTol', test.tol);
                    test.verifyEqual(mesh(m1).y(p1, k1), ...
                        mesh(m2).y(p2, k2), 'AbsTol', test.tol);
                end
            end
        end

        %> the edge-order gather of the nodal field must agree with the
        %> own-side trace of matEvaluateSurfValue on both the inner
        %> and the boundary edges
        function testGatherFieldToEdge(test)
            rng( 'default' );
            mesh = test.meshUnion;
            Nmesh = numel(mesh);
            fphys = cell( Nmesh, 1 );
            for m = 1:Nmesh
                fphys{m} = rand( mesh(m).cell.Np, mesh(m).K, 2 );
            end
            for n1 = 1:Nmesh
                edges = { mesh(n1).InnerEdge, mesh(n1).BoundaryEdge };
                for e = 1:2
                    edge = edges{e};
                    [ fM, ~ ] = edge.matEvaluateSurfValue( fphys );
                    %> the own-side trace lives on the owning mesh
                    m1 = edge.FToM(1, 1);
                    test.verifyEqual( gatherFieldToEdge( edge, fphys{m1} ), ...
                        fM, 'AbsTol', test.tol );
                    test.verifyEqual( gatherFieldToEdge( edge, fphys{m1}, 2 ), ...
                        fM(:,:,2), 'AbsTol', test.tol );
                end
            end
        end
    end
end
