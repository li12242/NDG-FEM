%======================================================================
%> @brief Calculate the quadrature points and their weights in the standard
%> quadrilateral element.
%>
%> The tensor-product rule is built from the 1-D Legendre-Gauss-Lobatto
%> points/weights, looping along the r-axis first.
%>
%> @param obj The StdQuad object
%> @param N Quadrature order; (N+1) points are used on each axis.
%>
%> @retval Nq Total number of quadrature points, (N+1)^2.
%> @retval rq r-coordinates of the quadrature points (column vector).
%> @retval sq s-coordinates of the quadrature points (column vector).
%> @retval tq Zero t-coordinates, kept for 3-D interface compatibility.
%> @retval wq Quadrature weights of all points.
%>
%> \ingroup NdgCell
%======================================================================
%> This class is part of the NDG-FEM software. 
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [Nq, rq, sq, tq, wq] = quad_coor_func(obj, N)
%QUAD_COOR_FUNC Quadrature nodes and weights of the reference quad
%   Detailed explanation goes here

np = N+1;
% [zq, w] = zwgl(np); % the 1D LGL quadrature points and their weights
[ zq, w ] = zwglj(np);
% loop along the r-axis first
rq = zq*ones(1, np);
sq = ones(np, 1)*zq';
rq = rq(:); 
sq = sq(:); 
wq = bsxfun(@times, w, w'); 
wq = wq(:);
tq = zeros(size(rq));
Nq = numel(rq);
end

