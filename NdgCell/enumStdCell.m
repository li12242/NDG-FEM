%> @brief Enumeration of the available standard cell types.
%
%> The int8 codes identify the reference cells (Point, Line, Tri,
%> Quad, PrismTri, PrismQuad) of the nodal element.
%>
%> \ingroup NdgCell
classdef enumStdCell < int8
    enumeration
        Point       (0)
        Line        (1)
        Tri         (2)
        Quad        (3)
        PrismTri    (4)
        PrismQuad   (5)
    end
end% classdef