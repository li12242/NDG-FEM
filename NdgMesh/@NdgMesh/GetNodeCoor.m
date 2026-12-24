%> @brief Project the vertex coordinates onto the nodal points.
%>
%> The x, y and z coordinates of the interpolation nodes are obtained
%> from the vertex coordinates with the projection matrix of the
%> reference cell.
%>
%> \ingroup NdgMesh
function obj = GetNodeCoor( obj )

    obj.x = obj.proj_vert2node(obj.vx);
obj.y = obj.proj_vert2node(obj.vy);
obj.z = obj.proj_vert2node(obj.vz);

end% func