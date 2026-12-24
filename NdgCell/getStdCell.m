%> @brief Construct the standard cell object of the given type and order.
%
%> For the 3-D prism cells the horizontal and the vertical polynomial
%> orders may differ; the optional third argument gives the vertical
%> order, which defaults to the isotropic choice Nz = N. The quad
%> prism is not implemented yet and raises an error instead.
%>
%> \ingroup NdgCell
function [ stdCell ] = getStdCell( N, type, Nz )
%GETSTDCELL Construct the standard cell object of the given type and order.
%
%   stdCell = getStdCell(N, type) constructs the reference cell of the
%   given type at order N. For the 3-D prism cells the horizontal and
%   vertical polynomial orders may differ; the optional third argument
%   gives the vertical order, which defaults to the isotropic choice
%   Nz = N.
%
%   The quad prism (enumStdCell.PrismQuad) is not implemented yet, so a
%   request for it raises an error instead of returning an empty object.

if (nargin < 3) || isempty(Nz)
    Nz = N;
end

switch type
    case enumStdCell.Point
        stdCell = StdPoint(N);
    case enumStdCell.Line
        stdCell = StdLine(N);
    case enumStdCell.Tri
        stdCell = StdTri(N);
    case enumStdCell.Quad
        stdCell = StdQuad(N);
    case enumStdCell.PrismTri
        stdCell = StdPrismTri(N, Nz);
    otherwise
        msgID = [mfilename, ':inputCellTypeError'];
        msgtext = ['The standard cell of type ', num2str(double(type)), ...
            ' is unknown or not implemented.'];
        ME = MException(msgID, msgtext);
        throw(ME);
end
end% func
