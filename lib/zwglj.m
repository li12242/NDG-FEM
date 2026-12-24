%> @brief Gauss-Lobatto-Legendre nodes and weights on [-1, 1].
%>
%> Pure-MATLAB fallback of the zwglj mex extension; the compiled mex
%> takes precedence when it is available.
%>
%> \ingroup Utilities
function [ z, w ] = zwglj( np )
%ZWGLJ Pure-MATLAB fallback of the zwglj mex extension.
%
% [z, w] = zwglj(np) returns the np Gauss-Lobatto-Jacobi nodes and
% weights (alpha = beta = 0) on [-1, 1]: the interval end points plus
% the zeros of P_{np-2}^{(1,1)}, computed as the eigenvalues of the
% symmetric tridiagonal Jacobi matrix (Golub-Welsch), mirroring the
% JacZeros kernel of the Polylib extension. The weights follow the
% Lobatto formula fac/P_{np-1}(z)^2 with the RAW (unnormalized)
% Legendre polynomial, exactly as the zwglj kernel of the extension.
% The compiled zwglj mex takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

if np == 1
    z = 0;
    w = 2;
    return
end

% interior nodes: zeros of P_{np-2}^{(1,1)} via the Jacobi matrix
zin = jacobiZeros( np - 2, 1, 1 );
z = [ -1; zin; 1 ];

% Lobatto weights: fac / P_{np-1}(z)^2 (raw Legendre values), with
% the end-point factors (both one for alpha = beta = 0)
p = rawJacobi( z, np - 1, 0, 0 );
fac = 2/( np*( np - 1 ) );
w = fac./( p.^2 );
end

function p = rawJacobi( r, n, alpha, beta )
% RAW (unnormalized) Jacobi polynomial through the three-term
% recurrence - the orthonormal scaling is deliberately skipped
apb = alpha + beta;
if n == 0
    p = ones( size( r ) );
    return
elseif n == 1
    p = 0.5*( alpha - beta + (alpha + beta + 2)*r );
    return
end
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

function z = jacobiZeros( n, alpha, beta )
% zeros of P_n^{(alpha,beta)}: eigenvalues of the symmetric
% tridiagonal matrix of the normalized recurrence
if n == 0
    z = zeros( 0, 1 );
    return
end
apb = alpha + beta;
a = zeros( n, 1 );
b = zeros( n - 1, 1 );
apbi = 2 + apb;
a(1) = ( beta - alpha )/apbi;
if n > 1
    b(1) = sqrt( 4*(1 + alpha)*(1 + beta)/((apbi + 1)*apbi*apbi) );
    a2b2 = beta^2 - alpha^2;
    for i = 1:n - 2
        apbi = 2*(i + 1) + apb;
        a(i + 1) = a2b2/((apbi - 2)*apbi);
        b(i + 1) = sqrt( 4*(i + 1)*(i + 1 + alpha)*(i + 1 + beta) ...
            *(i + 1 + apb)/((apbi^2 - 1)*apbi*apbi) );
    end
    apbi = 2*n + apb;
    a(n) = a2b2/((apbi - 2)*apbi);
end
T = diag( a ) + diag( b, 1 ) + diag( b, -1 );
z = sort( eig( T ) );
end
