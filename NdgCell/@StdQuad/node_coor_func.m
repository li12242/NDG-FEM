%======================================================================
%> @brief Compute the tensor-product LGL nodes on the reference square.
%>
%> The 1-D Legendre-Gauss-Lobatto points are taken along each axis and
%> expanded into the (r,s) tensor-product grid in j-major order.
%>
%> @param obj The StdQuad object
%> @param order Polynomial order N of the quadrilateral cell.
%>
%> @retval Np  Total number of nodes, (order+1)^2.
%> @retval r   r-coordinates of all nodes (column vector).
%> @retval s   s-coordinates of all nodes (column vector).
%> @retval t   Zero t-coordinates, kept for 3-D interface compatibility.
%>
%> \ingroup NdgCell
%======================================================================
%> This function is part of the NDGOM software. 
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ Np,r,s,t ] = node_coor_func( obj, order )
np = order+1;
[x,~] = zwglj(np);

r = x * ones(1, np);
s = ones(np, 1) * x';

r = r(:); 
s = s(:);
t = zeros(size(r));
Np = np*np;
end

