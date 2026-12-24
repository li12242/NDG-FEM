%> @brief Evaluate the vertical orthogonal polynomial of the prism basis.
%
%> The global basis index is mapped to the vertical polynomial index,
%> whose normalized Legendre polynomial is evaluated at the vertical
%> coordinate t.
%>
%> \ingroup NdgCell
function [ f ] = EvaluateVerticalOrthogonalFunc( obj, td, t )
%EVALUATEVERTICALORTHOGONALFUNC Evaluate the vertical orthogonal polynomial
%   Detailed explanation goes here

td2 = ceil( td / obj.Nph );
[ f ] = line_orthogonal_func( td2, t );

end

function [ f ] = line_orthogonal_func( ind, r )
f = JacobiP(r, 0, 0, ind-1);
end% func
