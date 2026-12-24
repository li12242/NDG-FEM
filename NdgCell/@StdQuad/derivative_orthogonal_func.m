%======================================================================
%> @brief Evaluate the r- and s-derivatives of the ind-th tensor-product
%> Legendre basis function on the reference square.
%>
%> The basis index is split as i = floor((ind-1)/(N+1)) and
%> j = mod(ind-1, N+1) in j-major ordering.
%>
%> @param obj The StdQuad object
%> @param N    Polynomial order of the quadrilateral cell.
%> @param ind  Linear index of the basis function (1-based).
%> @param r    r-coordinates of the evaluation points.
%> @param s    s-coordinates of the evaluation points.
%> @param t    Unused (kept for 3-D interface compatibility).
%>
%> @retval fdr r-derivative of the basis function at the points.
%> @retval fds s-derivative of the basis function at the points.
%> @retval fdt Zero array, kept for 3-D interface compatibility.
%>
%> \ingroup NdgCell
%======================================================================
%> This function is part of the NDGOM software. 
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ fdr, fds, fdt ] = derivative_orthogonal_func(obj, N, ind, r, s, t)

% j-major basis ordering (second index varies fastest), which matches
% orthogonal_func and the reference data
j = mod( ind - 1, N + 1 );
i = floor( (ind - 1) / (N + 1) );
% calculate the derivative basis function values.
fdr = GradJacobiP(r(:), 0, 0, i).*JacobiP(s(:), 0, 0, j);
fds = JacobiP(r(:), 0, 0, i).*GradJacobiP(s(:), 0, 0, j);
fdt = zeros(size(fdr));
end

