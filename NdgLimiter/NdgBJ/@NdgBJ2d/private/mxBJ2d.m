%> @brief Pure-MATLAB fallback of the 2d Barth-Jespersen mex kernel.
%>
%> Cells whose vertex-node values exceed the local vertex bounds are
%> rebuilt from their cell mean plus a scaled Green-Gauss gradient,
%> with the scale alpha from Kuzmin (2010), Eq. (16), exactly as the
%> compiled mex kernel does.
%>
%> \ingroup NdgLimiter
function flimit = mxBJ2d( f_Q, x, y, f_mean, xc, yc, area, v_min, ...
    v_max, fmask, EToV, ws )
%MXBJ2D Pure-MATLAB fallback of the mex extension.
%
% flimit = mxBJ2d(f_Q, x, y, f_mean, xc, yc, area, v_min, v_max,
% fmask, EToV, ws) applies the Barth-Jespersen slope limiter: cells
% whose vertex-node values exceed the local vertex bounds
% [v_min, v_max] are rebuilt from their cell mean plus a scaled
% Green-Gauss gradient, with the scale alpha from Kuzmin (2010),
% Eq. (16). The compiled mex takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

[Np, K] = size( f_Q );
Nfp = size( fmask, 1 );
Nv = size( EToV, 1 );
vnod = fmask( 1, : ); % the vertex node of every face

flimit = zeros( Np, K );
for k = 1:K
    vid = EToV( :, k );
    fvmax = v_max( vid );
    fvmin = v_min( vid );

    % troubled-cell detection on the vertex-node values
    fv = f_Q( vnod, k );
    if ~any( fv > fvmax | fv < fvmin )
        flimit( :, k ) = f_Q( :, k );
        continue % non-troubled cell
    end

    % Green-Gauss gradient with the segment normals (dy, -dx) between
    % the consecutive vertex nodes
    [gx, gy] = ggGradient( f_Q( :, k ), x( :, k ), y( :, k ), ...
        fmask, Nfp, Nv, ws, area( k ) );

    % BJ slope factor from the vertex bounds
    alpha = 1;
    for n = 1:Nv
        xv = x( vnod( n ), k );
        yv = y( vnod( n ), k );
        fvr = f_mean( k ) + gx*( xv - xc( k ) ) + gy*( yv - yc( k ) );
        if fvr > fvmax( n )
            alpha = min( alpha, ...
                min( 1, ( fvmax( n ) - f_mean( k ) )/( fvr - f_mean( k ) ) ) );
        elseif fvr < fvmin( n )
            alpha = min( alpha, ...
                min( 1, ( fvmin( n ) - f_mean( k ) )/( fvr - f_mean( k ) ) ) );
        end
    end

    flimit( :, k ) = f_mean( k ) + alpha*( ...
        gx*( x( :, k ) - xc( k ) ) + gy*( y( :, k ) - yc( k ) ) );
end
end

function [ gx, gy ] = ggGradient( f, x, y, fmask, Nfp, Nv, ws, area )
% Green-Gauss gradient: sum w*j*f*n dl / area over the boundary
% segments between the consecutive vertex nodes
gx = 0;
gy = 0;
sk = 0;
for fd = 1:Nv
    v1 = fmask( 1, fd );
    v2 = fmask( 1, mod( fd, Nv ) + 1 );
    dx = x( v2 ) - x( v1 );
    dy = y( v2 ) - y( v1 );
    j = sqrt( dx^2 + dy^2 )/2;
    for n = 1:Nfp
        sk = sk + 1;
        w = ws( sk );
        gx = gx + w*j*dy*f( fmask( n, fd ) );
        gy = gy - w*j*dx*f( fmask( n, fd ) );
    end
end
gx = gx/area;
gy = gy/area;
end
