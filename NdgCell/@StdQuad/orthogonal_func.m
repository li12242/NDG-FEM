function [ fval ] = orthogonal_func(obj, N, ind, r, s, t)

% j-major basis ordering (second index varies fastest), which matches the
% reference data and the filter in StdQuad/CutOffFilter
j = mod( ind - 1, N + 1 );
i = floor( (ind - 1) / (N + 1) );
fval = JacobiP( r(:), 0, 0, i ).*JacobiP( s(:), 0, 0, j );

end

