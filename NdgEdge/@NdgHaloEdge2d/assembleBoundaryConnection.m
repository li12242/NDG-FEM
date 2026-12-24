%> @brief Assign the boundary-condition type of each halo edge from
%> the BCToV vertex list.
%>
%> Matches the two vertices of every boundary edge against the
%> boundary-condition vertex pairs and stores the resulting type as an
%> enumBoundaryCondition array.
%>
%> \ingroup NdgEdge
function [ obj ] = assembleBoundaryConnection( obj, BCToV )
%ASSEMBLEBOUNDARYCONNECTION Assemble the connection of the boundary faces and vertices
%   Detailed explanation goes here

Ne = obj.Ne;
Nb = size( BCToV, 2 );

ftype = zeros( Ne, 1 );
for n = 1:Ne
    vert = sort( obj.FToV(:, n) );
    
    for m = 1:Nb
        vert1 = sort( BCToV(1:2, m) );
        
        if all( vert == vert1 )
            ftype(n) = BCToV( 3, m );
            break;
        end
    end
end

obj.ftype = enumBoundaryCondition( ftype );

end

