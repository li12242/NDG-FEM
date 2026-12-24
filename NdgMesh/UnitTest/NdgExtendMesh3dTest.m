%> @brief Unit tests for the 3d vertical extended mesh NdgExtendMesh3d.
%
%> The tests lock the construction invariants (the element and vertex
%> counts, the vertex stratification and the horizontal node
%> coordinates) and the inverse property of the 2d-3d field transfers
%> Extend2dField / VerticalColumnIntegralField.
%>
%> \ingroup NdgMesh
% ======================================================================
%> This class is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef NdgExtendMesh3dTest < matlab.unittest.TestCase
    
    properties( MethodSetupParameter )
        %> PrismQuad is not implemented yet (StdPrismQuad throws), so
        %> only the triangular prisms are covered
        type = {enumStdCell.PrismTri}
        order = {1, 2}
    end
    
    properties
        mesh3d
        mesh2d
        Nz = 3
        tol = 1e-10
    end
    
    methods( TestMethodSetup )
        function build_mesh( test, type, order )
            test.mesh2d = makeUniformTriMesh( order, ...
                [-1, 1], [-1, 1], 3, 3, ...
                repmat( enumBoundaryCondition.Clamped, 4, 1 ) );
            std = StdPrismTri( order, test.Nz );
            zs = ones( test.mesh2d.Nv, 1 );
            zb = ones( test.mesh2d.Nv, 1 ) - 2.0;
            test.mesh3d = NdgExtendMesh3d( std, test.mesh2d, zs, zb, ...
                test.Nz );
        end
    end
    
    methods( Test, ParameterCombination = 'sequential' )
        function test_construction( test )
            %> the extended mesh stacks Nz layers of the 2d elements
            test.verifyEqual( test.mesh3d.K, ...
                test.mesh2d.K * test.Nz, 'element count' );
            test.verifyEqual( test.mesh3d.Nv, ...
                test.mesh2d.Nv * (test.Nz + 1), 'vertex count' );
            test.verifyTrue( all( test.mesh3d.EToV(:) >= 1 & ...
                test.mesh3d.EToV(:) <= test.mesh3d.Nv ), ...
                'EToV must index into the vertex array' );
            test.verifyTrue( all( test.mesh3d.J(:) > 0 ), ...
                'the element Jacobian must be positive' );
        end
        
        function test_verticalVertexStratification( test )
            %> the vertical coordinates interpolate linearly between
            %> the surface (sigma = 1) and the bottom (sigma = 0); vz
            %> is stored as an Nv x (Nz+1) outer product
            sigma = linspace( 1, 0, test.Nz + 1 );
            expected = ones( test.mesh2d.Nv, 1 ) * sigma ...
                + ( ones( test.mesh2d.Nv, 1 ) - 2.0 ) * ( 1 - sigma );
            test.verifyLessThan( max( abs( test.mesh3d.vz - expected ), ...
                [], 'all' ), test.tol, ...
                'the layers must be linearly stratified' );
            test.verifyEqual( max( test.mesh3d.vz(:) ), 1, ...
                'the surface vertices must lie at z = zs' );
            test.verifyEqual( min( test.mesh3d.vz(:) ), -1, ...
                'the bottom vertices must lie at z = zb' );
        end
        
        function test_horizontalCoordinatesMatch2dMesh( test )
            %> the horizontal node coordinates of every vertical block
            %> of every layer must reproduce the 2d mesh; the vertical
            %> node blocks are the trailing dimension (Np = Np2*Npz)
            Np2 = test.mesh2d.cell.Np;
            Npz = test.mesh3d.cell.Npz;
            for k = 1:test.mesh3d.K
                j = ceil( k / test.Nz ); % the 2d element of this column
                blocks = reshape( test.mesh3d.x(:, k), Np2, Npz );
                test.verifyEqual( blocks, repmat( test.mesh2d.x(:, j), ...
                    1, Npz ), 'layer x coordinates' );
                blocks = reshape( test.mesh3d.y(:, k), Np2, Npz );
                test.verifyEqual( blocks, repmat( test.mesh2d.y(:, j), ...
                    1, Npz ), 'layer y coordinates' );
            end
        end
        
        function test_columnIntegralOfExtendedField( test )
            %> a 2d field extended along the vertical direction is
            %> constant along z, so its column integral must be the
            %> field times the total depth (zs - zb)
            rng( 'default' );
            field2d = rand( test.mesh2d.cell.Np, test.mesh2d.K );
            field3d = test.mesh3d.Extend2dField( field2d );
            test.verifyEqual( size( field3d ), ...
                [test.mesh3d.cell.Np, test.mesh3d.K], 'extended size' );
            integral = test.mesh3d.VerticalColumnIntegralField( field3d );
            test.verifyLessThan( max( abs( integral - 2*field2d ), ...
                [], 'all' ), test.tol, ...
                'the column integral of a z-constant field is H*f' );
        end
        
        function test_assembleUnion( test )
            %> the 3d union factory finishes the five edge structures
            %> of every mesh; the vertex space is inherited from the
            %> 2d layer, so a disjoint 2d union keeps the meshes
            %> disconnected all the way up to the 3d edges
            bc = repmat( enumBoundaryCondition.Clamped, 4, 1 );
            [ mesh2dA, bcA ] = makeUniformTriMesh( 1, [-1, 1], ...
                [-1, 1], 3, 3, bc );
            mesh2dB = makeUniformTriMesh( 1, [-1, 1], [-1, 1], 3, 3, bc );
            mesh2dU = NdgMesh2d.assembleUnion( {mesh2dA, mesh2dB}, ...
                {bcA, bcA} );
            std = StdPrismTri( 1, test.Nz );
            zs = ones( mesh2dU(1).Nv, 1 );
            zb = zs - 2.0;
            meshA = NdgExtendMesh3d( std, mesh2dU(1), zs, zb, test.Nz );
            meshB = NdgExtendMesh3d( std, mesh2dU(2), zs, zb, test.Nz );
            meshes = NdgExtendMesh3d.assembleUnion( {meshA, meshB} );
            
            for m = 1:2
                %> the five edge structures must be built
                test.verifyClass( meshes(m).InnerEdge, 'NdgSideEdge3d' );
                test.verifyClass( meshes(m).BottomEdge, ...
                    'NdgBottomInnerEdge3d' );
                test.verifyClass( meshes(m).BoundaryEdge, 'NdgHaloEdge3d' );
                test.verifyClass( meshes(m).BottomBoundaryEdge, ...
                    'NdgBottomHaloEdge3d' );
                test.verifyClass( meshes(m).SurfaceBoundaryEdge, ...
                    'NdgSurfaceHaloEdge3d' );
                %> the disjoint 2d union must keep the meshes
                %> disconnected in the 3d element connections
                test.verifyTrue( all( meshes(m).EToM(:) == m ), ...
                    'the meshes must not connect to each other' );
            end
            
            %> the guards must reject the wrong arguments
            test.verifyError( @() NdgExtendMesh3d.assembleUnion( meshA ), ...
                'NdgExtendMesh3d:NotACellArray' );
        end
    end
end
