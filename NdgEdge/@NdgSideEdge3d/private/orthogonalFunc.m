%> @brief Evaluate the tensor-product Jacobi basis function of a
%> side-face node.
%>
%> The linear index is split into the horizontal order i and the
%> vertical order j, and the basis is the product of the two 1-D
%> Legendre (Jacobi 0,0) polynomials.
%>
%> \ingroup NdgEdge
function f = orthogonalFunc( ind, Nh, r, s )
    i = mod( ind - 1, Nh + 1 );
    j = floor( (ind - 1) / (Nh + 1) );

    f = JacobiP( r(:), 0, 0, i ) .* JacobiP( s(:), 0, 0, j );
end