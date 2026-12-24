%> @brief Evaluate the ind-th orthogonal basis function of the triangular prism at (r, s, t).
%
%> The prism basis is the product of the horizontal triangular and
%> the vertical Legendre orthogonal polynomials, as assembled in
%> AssembleVandMatrix. The horizontal and vertical polynomial indices
%> are derived from the global basis index ind.
%>
%> \ingroup NdgCell
function [ fun ] = orthogonal_func( obj, N1, N2, ind, r, s, t )
%ORTHOGONAL_FUNC Values of the ind-th orthogonal basis function at (r,s,t).
%
% The prism basis functions are the product of the horizontal (triangular)
% and the vertical (Legendre) orthogonal polynomials, as assembled in
% AssembleVandMatrix. The horizontal/vertical polynomial indices are
% derived from the global basis index `ind`, so the order arguments N1/N2
% only enter through the callers' quadrature rule.

fun = obj.EvaluateHorizontalOrthogonalFunc( N1, ind, r, s ) .* ...
    obj.EvaluateVerticalOrthogonalFunc( ind, t );

end% func
