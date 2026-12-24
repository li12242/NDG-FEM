%> @brief Pure-MATLAB fallback of the 2d vertex slope-limiter kernel.
%>
%> A cell whose vertex-node values leave the [fvmin, fvmax] band of
%> its vertices is rebuilt from its cell mean plus the WENO-weighted
%> gradient of its vertex averages; untouched cells pass through
%> unchanged, exactly as the compiled mex kernel does.
%>
%> \ingroup NdgLimiter
function flimit = mxVertLimit2d( fvar, x, y, xc, yc, vx, vy, ...
    fvert, fvmin, fvmax, cvar, EToV, Fmask )
%MXVERTLIMIT2D Pure-MATLAB fallback of the mex extension.
%
% flimit = mxVertLimit2d(fvar, x, y, xc, yc, vx, vy, fvert, fvmin,
% fvmax, cvar, EToV, Fmask) applies the vertex-based slope limiter:
% a cell whose vertex values (the first node of each face) leave the
% [fvmin, fvmax] band of its vertices is rebuilt from its cell mean
% plus the WENO-weighted gradient of its vertex averages (the
% sub-gradients of consecutive vertex pairs, weighted by
% 1/(|grad|^2^0.5 + eps)^2); the untouched cells pass through
% unchanged, exactly as the mex kernel does. The compiled mex takes
% precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

[Np, K] = size( fvar );
Nv = size( EToV, 1 );
flimit = zeros( Np, K );
for k = 1:K
    vid = EToV( :, k );
    cellvx = vx( vid );
    cellvy = vy( vid );
    trouble = false;
    cellvf = zeros( Nv, 1 );
    for n = 1:Nv
        %> the first node of each face is the vertex
        nodeId = Fmask( 1, n );
        cellvf( n ) = fvar( nodeId, k );
        if ( cellvf( n ) > fvmax( vid( n ) ) )
            trouble = true;
            cellvf( n ) = fvert( vid( n ) );
        elseif ( cellvf( n ) < fvmin( vid( n ) ) )
            trouble = true;
            cellvf( n ) = fvert( vid( n ) );
        end
    end
    if ( trouble )
        %> WENO-weighted gradient of the vertex averages
        [gfx, gfy] = vertexWeightedGradient( cellvx, cellvy, cellvf, ...
            xc( k ), yc( k ), cvar( k ) );
        flimit( :, k ) = cvar( k ) + ( x( :, k ) - xc( k ) )*gfx ...
            + ( y( :, k ) - yc( k ) )*gfy;
    else
        flimit( :, k ) = fvar( :, k );
    end
end
end

function [ gfx, gfy ] = vertexWeightedGradient( cellvx, cellvy, ...
    cellvf, xc, yc, fc )
% WENO-weighted gradient: solve the 2x2 slope system of every
% consecutive vertex pair and average the sub-gradients with the
% weights w = 1/(sqrt(|grad|^2) + eps)^2 (eps = 1e-12, as in the
% mex kernel)
EPS = 1e-12;
Nsub = numel( cellvx );
sgfx = zeros( Nsub, 1 );
sgfy = zeros( Nsub, 1 );
sdet = zeros( Nsub, 1 );
for n = 1:Nsub
    l1 = n;
    l2 = mod( n, Nsub ) + 1;
    a = [cellvx( l1 ) - xc, cellvy( l1 ) - yc; ...
        cellvx( l2 ) - xc, cellvy( l2 ) - yc];
    f = [cellvf( l1 ) - fc; cellvf( l2 ) - fc];
    g = a\f;
    sgfx( n ) = g( 1 );
    sgfy( n ) = g( 2 );
    sdet( n ) = g( 1 )^2 + g( 2 )^2;
end
w = ( sqrt( sdet ) + EPS ).^(-2);
gfx = sum( w.*sgfx )/sum( w );
gfy = sum( w.*sgfy )/sum( w );
end
