%> @brief Evaluate the derivative of the orthonormal Jacobi polynomial.
%>
%> Pure-MATLAB fallback of the GradJacobiP mex extension; the
%> compiled mex takes precedence when it is available.
%>
%> \ingroup Utilities
function dp = GradJacobiP( r, alpha, beta, n )
%GRADJACOBIP Pure-MATLAB fallback of the GradJacobiP mex extension.
%
% dp = GradJacobiP(r, alpha, beta, n) evaluates the derivative of the
% orthonormal Jacobi polynomial P_n^{(alpha,beta)} at the points r
% through the identity (GradjacobiP kernel of the Polylib extension)
%   dP~_n^{(a,b)}/dx = sqrt(n(n+a+b+1)) * P~_{n-1}^{(a+1,b+1)}(x),
% which stays finite at the interval end points. The compiled
% GradJacobiP mex takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

r = r(:);
if n < 1
    dp = zeros( size(r) );
else
    dp = sqrt( n*(n + alpha + beta + 1) ) * ...
        JacobiP( r, alpha + 1, beta + 1, n - 1 );
end
end
