%> @brief Unit tests for the 3d vertical extended mesh NdgExtendMesh3d.
%
%> The tests lock the construction invariants (the element and vertex
%> counts, the vertex stratification and the horizontal node
%> coordinates) and the inverse property of the 2d-3d field transfers
%> Extend2dField / VerticalColumnIntegralField.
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
    end
end
