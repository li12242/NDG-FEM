%> @brief Evaluate the derivative matrices of the nodal basis at the given points.
%
%> The derivatives of every orthogonal basis function are evaluated at
%> the coordinates (r, s, t) and left-divided by the Vandermonde
%> matrix, which yields the derivative matrices (fDr, fDs, fDt).
%>
%> \ingroup NdgCell
function [ fDr, fDs, fDt ] = nodal_derivative_func( obj, r, s, t )
Nr = numel( r );
Vr = zeros(Nr, obj.Np);
Vs = zeros(Nr, obj.Np);
Vt = zeros(Nr, obj.Np);
for n = 1:obj.Np
    [Vr(:, n), Vs(:, n), Vt(:, n)] = ...
        obj.derivative_orthogonal_func(obj.N, n, r, s, t);
end
fDr = Vr/obj.V;
fDs = Vs/obj.V;
fDt = Vt/obj.V;
end