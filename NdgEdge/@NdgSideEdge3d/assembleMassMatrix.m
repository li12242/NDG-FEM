%> @brief Assemble the mass matrix of the vertical side faces of the
%> 3-D mesh.
%>
%> Builds the (N+1)x(Nz+1) tensor-product interpolation nodes and the
%> corresponding mass matrix from the orthogonal face basis.
%>
%> \ingroup NdgEdge
function obj = assembleMassMatrix( obj, N, Nz )    
    
    Nph = N + 1; 
    Npz = Nz + 1; 
    Nfp = Nph * Npz;

    [ r, s ] = assembleInpterpNode( N, Nz );
    
    V = zeros( Nfp, Nfp );
    for i = 1 : Nfp
        V(:, i) = orthogonalFunc( i, N, r, s );
    end

    invV = inv(V);
    M = (invV')*invV;
    
    obj.Nfp = Nfp;
    obj.M = M;
    
end
