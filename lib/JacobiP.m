%> @brief Evaluate the orthonormal Jacobi polynomial P_n^{(alpha,beta)}.
%>
%> Pure-MATLAB fallback of the JacobiP mex extension; the compiled
%> mex takes precedence when it is available.
%>
%> \ingroup Utilities
function p = JacobiP( r, alpha, beta, n )
%JACOBIP Pure-MATLAB fallback of the JacobiP mex extension.
%
% p = JacobiP(r, alpha, beta, n) evaluates the orthonormal Jacobi
% polynomial P_n^{(alpha,beta)} at the points r: the standard
% three-term recurrence followed by the orthonormal scaling
%   sqrt( (2n+a+b+1)/2^(a+b+1) * G(n+a+b+1) n! / (G(n+a+1) G(n+b+1)) ),
% mirroring the jacobiP kernel of the Polylib extension. The compiled
% JacobiP mex takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

r = r(:);
if n == 0
    p = ones( size(r) );
elseif n == 1
    p = 0.5*( alpha - beta + (alpha + beta + 2)*r );
else
    apb = alpha + beta;
    polyn2 = ones( size(r) );
    polyn1 = 0.5*( alpha - beta + (alpha + beta + 2)*r );
    p = polyn1;
    for k = 2:n
        a1 = 2*k*(k + apb)*(2*k + apb - 2);
        a2 = (2*k + apb - 1)*(alpha^2 - beta^2);
        a3 = (2*k + apb - 2)*(2*k + apb - 1)*(2*k + apb);
        a4 = 2*(k + alpha - 1)*(k + beta - 1)*(2*k + apb);
        p = (a2/a1 + a3/a1.*r).*polyn1 - a4/a1.*polyn2;
        polyn2 = polyn1;
        polyn1 = p;
    end
end
% orthonormal scaling of the Polylib jacobiP kernel
nfac = (2*n + alpha + beta + 1)/2^(alpha + beta + 1) ...
    *gamma( n + alpha + beta + 1 )*factorial( n ) ...
    /gamma( n + alpha + 1 )/gamma( n + beta + 1 );
p = sqrt( nfac )*p;
end
