%> @brief Pure-MATLAB fallback of the vertex-average mex kernel.
%>
%> For every vertex of the mesh union, evaluate the weighted average
%> of the cell means of the connected cells, together with their
%> minimum and maximum, exactly as the compiled mex kernel does.
%>
%> \ingroup NdgLimiter
function [ fvert, fvmin, fvmax ] = mxEvaluateVertAverage( cvar, Nv, ...
    Nvc, VToM, VToK, VToW )
%MXEVALUATEVERTAVERAGE Pure-MATLAB fallback of the mex extension.
%
% [fvert, fvmin, fvmax] = mxEvaluateVertAverage(cvar, Nv, Nvc, VToM,
% VToK, VToW) evaluates, for every vertex of the mesh union, the
% weighted average (VToW weights) of the cell means cvar of all cells
% connected to the vertex (VToM/VToK, the first Nvc per vertex are
% valid), together with their minimum and maximum. The compiled mex
% takes precedence when it is available.

% ======================================================================
%> This file is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

maxNk = size( VToM, 1 );
valid = ( 1:maxNk )' <= Nvc( : )'; % maxNk x Nv connectivity mask

% gather the cell mean of every (valid) vertex-cell slot
vals = zeros( size( VToM ) );
for m = 1:numel( cvar )
    sel = valid & ( VToM == m );
    vals( sel ) = cvar{m}( VToK( sel ) );
end

% weighted vertex average (invalid slots contribute zero)
fvert = sum( vals.*VToW.*valid, 1 )';

% vertex extrema over the valid slots only
valsMin = vals;
valsMin( ~valid ) = inf;
valsMax = vals;
valsMax( ~valid ) = -inf;
fvmin = min( valsMin, [], 1 )';
fvmax = max( valsMax, [], 1 )';
end
