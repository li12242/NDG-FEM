%> @brief Standard quadrilateral cell class.
%
%> The reference square [-1,1]^2 uses the tensor-product Legendre
%> basis and the warp-and-blend LGL nodes; the constant properties
%> define the vertex coordinates and the face-to-vertex connectivity.
%>
%> \ingroup NdgCell
classdef StdQuad < StdCell
    
    properties(Constant)
        type = enumStdCell.Quad
        Nv = 4
        LAV = 4
        vr = [-1,  1,  1, -1]'
        vs = [-1, -1,  1,  1]'
        vt = [ 0,  0,  0,  0]'
        Nfv = [2,2,2,2]'
        FToV = [1,2; 2,3; 3,4; 4,1]'
        Nface = 4
        faceType = [...
            enumStdCell.Line, ...
            enumStdCell.Line, ...
            enumStdCell.Line, ...
            enumStdCell.Line]
    end
    
    methods(Access=protected)
        [Np, r,s,t] = node_coor_func(obj, N);
        [dr, ds, dt] = derivative_orthogonal_func(obj, N, ind, r, s, t);
        [Nq, rq, sq, tq, wq] = quad_coor_func(obj, N);
    end
    
    methods
        function obj = StdQuad(N)
            obj = obj@StdCell(N);
        end
        
        [ nx, ny, nz, Js ] = assembleNormalVector( obj, x, y, z );
        
        function [ rx, ry, rz, sx, sy, sz, tx, ty, tz, J ] = assembleJacobianMatrix( obj, x, y, z )
            xr = obj.Dr * x; xs = obj.Ds * x;
            yr = obj.Dr * y; ys = obj.Ds * y;
            J = -xs .* yr + xr .* ys;
            
            rx =   ys ./ J; sx = - yr ./ J;
            ry = - xs ./ J; sy =   xr ./ J;
            
            rz = ones( size(x) );
            sz = ones( size(x) );
            tx = ones( size(x) );
            ty = ones( size(x) );
            tz = ones( size(x) );
        end
        
        function [ Filter ] = CutOffFilter( obj, Nc, frac )
            filterdiag = ones( obj.Np, 1);
            
            % build exponential filter
            sk = 1;
            for i=0:obj.N
                for j=0:obj.N
                    if ( (i>=Nc) || (j>=Nc) )
                        filterdiag(sk) = frac;
                    end
                    sk = sk + 1;
                end
            end
            
            Filter = obj.V*diag(filterdiag)/(obj.V);
        end
        
        f = orthogonal_func(obj, N, ind, r, s, t);
        
        function node_val = project_vert2node(obj, vert_val)
            node_val = 0.25*(...
                (1-obj.r).*(1-obj.s)*vert_val(1,:) + ...
                (1+obj.r).*(1-obj.s)*vert_val(2,:) + ...
                (1+obj.r).*(1+obj.s)*vert_val(3,:) + ...
                (1-obj.r).*(1+obj.s)*vert_val(4,:) );
        end
        
    end% methods
    
end

