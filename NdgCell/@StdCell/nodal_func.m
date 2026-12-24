%> @brief Evaluate all nodal basis functions at the given points.
%
%> The values of every orthogonal basis function at (r, s, t) are
%> left-divided by the Vandermonde matrix, which yields the nodal
%> (Lagrange) basis functions.
%>
%> \ingroup NdgCell
function [ func ] = nodal_func(obj, r, s, t)
func = zeros(numel(r), obj.Np);
for n = 1:obj.Np
    func(:, n) = obj.orthogonal_func(obj.N, n, r, s, t);
end
func = func/obj.V;
end