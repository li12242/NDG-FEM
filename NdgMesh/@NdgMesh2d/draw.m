%> @brief Draw the nodal field on the 2-D mesh with trisurf.
%>
%> Each element is split into sub-triangles and the field is drawn with
%> trisurf. The sub-element triangulation is assembled on the first
%> call and the surface handle is reused (updated) by the later calls,
%> so the function can also be used for animations.
%>
%> \ingroup NdgMesh
function draw( obj, zvar )

% draw the nodal field on the 2d mesh with trisurf.
%
%   draw( obj, zvar )
%
% Each element is split into sub-triangles and the field is drawn with
% trisurf. The sub-element triangulation is assembled on the first call
% and the surface handle is reused (updated) by the later calls, so the
% function can also be used for animations.

% assemble the sub-element triangulation once
if isempty( obj.drawTri )
    obj.drawTri = buildTriangulation( obj );
end

% check the figure is created and not removed
isFigureExit = ~isempty( obj.figureHandle ) ...
    && isvalid( obj.figureHandle );

if isFigureExit
    set( obj.figureHandle, ...
        'Vertices', [ obj.x(:), obj.y(:), zvar(:) ], ...
        'FaceVertexCData', zvar(:) );
else
    obj.figureHandle = trisurf( obj.drawTri, ...
        obj.x(:), obj.y(:), zvar(:) );
    box on;
    grid on;
end

end% func

function tri = buildTriangulation( obj )
% assemble the global sub-element triangulation used for drawing

Np = obj.cell.Np;
K = obj.K;

if ( obj.cell.type == enumStdCell.Tri )
    [ Ncell, SEToV ] = initTriTriangulation( obj.cell.N );
elseif ( obj.cell.type == enumStdCell.Quad )
    [ Ncell, SEToV ] = initQuadTriangulation( obj.cell.N );
else
    msgID = [mfilename, ':UnsupportedCellType'];
    msgtext = 'Only the triangle and quadrilateral cells can be drawn.';
    throw( MException(msgID, msgtext) );
end

tri = zeros( Ncell*K, 3 );
sk = 1;
for i = 1:K
    vert = ( i - 1 )*Np;
    for j = 1:Ncell
        tri( sk, : ) = vert + SEToV( :, j );
        sk = sk + 1;
    end
end

end% func

function [ Ncell, SEToV ] = initTriTriangulation( N )
% split one triangle of order N into N^2 sub-triangles
Np = ( N + 1 )*( N + 2 )/2;
Ncell = N^2;
SEToV = zeros( 3, Ncell );

sk = 1;
s2 = Np;
s1 = Np - 2;
for row = 1:N
    v1 = s2; v2 = s1;
    for kb = 1:row
        SEToV( :, sk ) = [ v1, v2, v2 + 1 ]';
        v1 = v1 + 1; v2 = v2 + 1; sk = sk + 1;
    end

    v1 = s2; v2 = s1;
    for kt = 1:row - 1
        SEToV( :, sk ) = [ v1, v2 + 1, v1 + 1 ]';
        v1 = v1 + 1; v2 = v2 + 1; sk = sk + 1;
    end

    s1 = s1 - ( row + 2 );
    s2 = s2 - ( row + 1 );
end

end% func

function [ Ncell, SEToV ] = initQuadTriangulation( N )
% split one quadrilateral of order N into 2*N^2 sub-triangles
Np = ( N + 1 )^2;
Ncell = N^2*2;
SEToV = zeros( 3, Ncell );

sk = 1;
s2 = Np - N;
s1 = s2 - ( N + 1 );
for row = 1:N
    v1 = s1; v2 = s2;
    for kb = 1:N
        SEToV( :, sk ) = [ v1, v1 + 1, v2 ]';
        v1 = v1 + 1; v2 = v2 + 1; sk = sk + 1;
    end

    v1 = s1; v2 = s2;
    for kt = 1:N
        SEToV( :, sk ) = [ v1 + 1, v2 + 1, v2 ]';
        v1 = v1 + 1; v2 = v2 + 1; sk = sk + 1;
    end

    s1 = s1 - ( N + 1 );
    s2 = s2 - ( N + 1 );
end

end% func
