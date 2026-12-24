%> @brief Base class of the quadrature-free strong-form solvers.
%> 
%> Assembles and stores the differentiation matrices, the geometric
%> factors, the Jacobian determinant, the outward normal vectors and
%> the LIFT matrix of each mesh, which the strong-form solvers use to
%> evaluate the volume and surface terms.
%> \ingroup NdgPhys
classdef NdgQuadFreeStrongFormSolver < handle
    
    properties ( SetAccess = protected )
        %> differential matrix
        Dr, Ds, Dt
        %> Jacobian matrix entries
        rx, ry, rz
        sx, sy, sz
        tx, ty, tz
        %> determination of Jacobian matrix
        J
        %> outward normal vector and surface Jacobian (1d/2d mesh-based
        %> solvers)
        nx
        ny
        Js
        %> lift matrix (1d only)
        LIFT
    end
    
    methods
        function obj = NdgQuadFreeStrongFormSolver( phys )
            cell_struct = cell( phys.Nmesh, 1 );
            obj.Dr = cell_struct;
            obj.Ds = cell_struct;
            obj.Dt = cell_struct;
            % obj.LIFT = cell_struct;
            obj.rx = cell_struct;
            obj.ry = cell_struct;
            obj.rz = cell_struct;
            obj.sx = cell_struct;
            obj.sy = cell_struct;
            obj.sz = cell_struct;
            obj.tx = cell_struct;
            obj.ty = cell_struct;
            obj.tz = cell_struct;
            obj.J = cell_struct;
            obj.nx = cell_struct;
            obj.Js = cell_struct;
            obj.LIFT = cell_struct;
            % obj.nx = cell_struct;
            % obj.ny = cell_struct;
            % obj.nz = cell_struct;
            % obj.Js = cell_struct;
            
            for m = 1:phys.Nmesh
                mesh = phys.meshUnion( m );
                obj.Dr{m} = mesh.cell.Dr;
                obj.Ds{m} = mesh.cell.Ds;
                obj.Dt{m} = mesh.cell.Dt;

                obj.rx{m} = mesh.rx; obj.ry{m} = mesh.ry; obj.rz{m} = mesh.rz;
                obj.sx{m} = mesh.sx; obj.sy{m} = mesh.sy; obj.sz{m} = mesh.sz;
                obj.tx{m} = mesh.tx; obj.ty{m} = mesh.ty; obj.tz{m} = mesh.tz;
                obj.J{m} = mesh.J;
                
                % the 1d solvers still rely on the legacy face-node API
                if ( mesh.type == enumMeshDim.One )
                    [ obj.nx{m} ] = mesh.cell.assembleNormalVector( mesh.x, mesh.y, mesh.z );
                    [ obj.Js{m} ] = ones( mesh.cell.TNfp, mesh.K );
                    [ obj.LIFT{m} ] = NdgQuadFreeStrongFormSolver.assembleLiftMatrix( mesh.cell );
                end
                % the 2d weak-form solvers use the mesh-based face-node API
                if ( mesh.type == enumMeshDim.Two )
                    [ obj.nx{m}, obj.ny{m}, ~, obj.Js{m} ] = ...
                        mesh.cell.assembleNormalVector( mesh.x, mesh.y, mesh.z );
                    [ obj.LIFT{m} ] = NdgQuadFreeStrongFormSolver.assembleLiftMatrix( mesh.cell );
                    % build the cached edge-node connection (eidM/eidP)
                    mesh.assembleEdgeNode();
                end
                % [ obj.rx{m}, obj.ry{m}, obj.rz{m}, ...
                %     obj.sx{m}, obj.sy{m}, obj.sz{m}, ...
                %     obj.tx{m}, obj.ty{m}, obj.tz{m}, obj.J{m} ] ...
                %     = obj.assembleJacobianFactor( mesh );
            end
        end
    end
    
    methods( Static )
        function LIFT = assembleLiftMatrix( cell )
            % Lift matrix for the mesh-based face-node solvers:
            % LIFT = M^{-1} * Me, where the face load operator Me carries
            % the face mass matrix of each face (a single unit entry for
            % point faces, StdLine for 2d line faces).
            Mes = zeros(cell.Np, cell.TNfp);
            sk = 1;
            for f = 1:cell.Nface
                % the mesh-based solvers are 1d/2d, so the faces are
                % either points (unit face mass) or lines (StdLine mass)
                if ( cell.faceType(f) == enumStdCell.Line )
                    Mb = StdLine( cell.N ).M;
                else
                    Mb = 1;
                end
                row = cell.Fmask(:, f);
                row = row(row ~= 0);
                Nfp = cell.Nfp(f);
                Mes(row, sk:(sk+Nfp-1)) = Mb;
                sk = sk + Nfp;
            end
            LIFT = cell.invM * Mes;
        end
    end
    
end

