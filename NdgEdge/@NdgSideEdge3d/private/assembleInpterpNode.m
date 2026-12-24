%> @brief Assemble the tensor-product Gauss-Lobatto interpolation
%> nodes on a vertical side face.
%>
%> Uses the Gauss-Lobatto-Jacobi points of the horizontal and vertical
%> directions to fill the (r, s) coordinates of the Nfp face nodes.
%>
%> \ingroup NdgEdge
function [ r, s ] = assembleInpterpNode( Nh, Nz )
    [ xh, ~ ] = zwglj( Nh + 1 );
    [ xz, ~ ] = zwglj( Nz + 1 );
    r = xh * ones( 1, Nz + 1 );
    s = ones( Nh + 1, 1 ) * xz';
    
    r = r(:); 
    s = s(:);
end