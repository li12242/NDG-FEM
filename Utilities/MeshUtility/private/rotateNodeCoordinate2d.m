%======================================================================
%> @brief Rotate the node counter-clockwise with theta radian
%>
%> Each node (x,y) is rotated around the centre (xc,yc) by the angle
%> theta using a standard 2-D rotation matrix.
%>
%> @param x     x-coordinates of the nodes.
%> @param y     y-coordinates of the nodes.
%> @param xc    x-coordinate of the rotation centre.
%> @param yc    y-coordinate of the rotation centre.
%> @param theta Rotation angle in radians (counter-clockwise).
%>
%> @retval x Rotated x-coordinates of the nodes.
%> @retval y Rotated y-coordinates of the nodes.
%> \ingroup MeshUtility
%======================================================================
%> This function is part of the NDGOM software. 
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ x, y ] = rotateNodeCoordinate2d( x, y, xc, yc, theta )

dx = x - xc;
dy = y - yc;

dx1 = cos(theta) * dx - sin(theta) * dy;
dy1 = sin(theta) * dx + cos(theta) * dy;

x = dx1 + xc;
y = dy1 + yc;

end% func

