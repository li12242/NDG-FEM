%> @brief Evaluate the ind-th orthogonal basis function of the reference square.
%
%> The tensor-product basis is the product of two Legendre (Jacobi)
%> polynomials in r and s, using the j-major ordering that matches
%> the reference data and the cut-off filter.
%>
%> \ingroup NdgCell
function [ fval ] = orthogonal_func(obj, N, ind, r, s, t)

% j-major basis ordering (second index varies fastest), which matches the
% reference data and the filter in StdQuad/CutOffFilter
j = mod( ind - 1, N + 1 );
i = floor( (ind - 1) / (N + 1) );
fval = JacobiP( r(:), 0, 0, i ).*JacobiP( s(:), 0, 0, j );

end

