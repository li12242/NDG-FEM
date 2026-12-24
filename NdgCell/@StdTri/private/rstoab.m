%> @brief Map the (r, s) coordinates of the reference triangle to the (a, b) collapsed square.
%
%> The Duffy collapsing transformation a = 2(1+r)/(1-s) - 1, b = s
%> maps the standard triangle onto the reference square.
%>
%> \ingroup NdgCell
function [ a,b ] = rstoab( r,s )
% RSTOAB Transfer the coordinates from (r,s) in triangle to (a,b) in square
Np = length(r); a = zeros(Np,1);
for n=1:Np
    if(s(n) ~= 1)
        a(n) = 2*(1+r(n))/(1-s(n))-1;
    else
        a(n) = -1;
    end
end
b = s;
end% func