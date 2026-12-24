function [ node_val ] = project_vert2node( obj, vert_val )
%PROJECT_VERT2NODE Project the vertex values onto the nodal points
%   Detailed explanation goes here

t1 = 0.5*( (1-obj.t)*vert_val(1,:) + (1+obj.t)*vert_val(4,:) );
t2 = 0.5*( (1-obj.t)*vert_val(2,:) + (1+obj.t)*vert_val(5,:) );
t3 = 0.5*( (1-obj.t)*vert_val(3,:) + (1+obj.t)*vert_val(6,:) );

node_val = 0.5*( -(obj.r+obj.s) .* t1 + (1+obj.r) .* t2 + (1+obj.s) .* t3 );
end
