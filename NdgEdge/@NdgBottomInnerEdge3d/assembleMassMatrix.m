%> @brief Assemble the mass matrix of the bottom-surface inner edges
%> from the 2-D standard element.
%>
%> \ingroup NdgEdge
function obj = assembleMassMatrix( obj, N, Nz )
    
    if ( obj.mesh.cell.type == enumStdCell.PrismTri )
        cell = StdTri(N);
        Nfp = cell.Np;
        M = cell.M;
    elseif( obj.mesh.cell.type == enumStdCell.PrismQuad )
        cell = StdQuad(N);
        Nfp = cell.Np;
        M = cell.M;
    end
    
    obj.Nfp = Nfp;
    obj.M = M;
end