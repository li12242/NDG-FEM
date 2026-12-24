%> @brief Exact solution of the ideal 1-D dam-break Riemann problem.
%>
%> \ingroup SWE
function [ h, u ] = getExactDamBreak1d( gra, hl, hr, xc, x, time )
%GETEXACTDAMBREAK1D Exact solution of the ideal dam-break Riemann problem
%
%   [ h, u ] = getExactDamBreak1d( gra, hl, hr, xc, x, time ) evaluates
%   the exact solution of the ideal dam-break problem on the flat bed
%   at the time t: still water of the depth hl upstream (x < xc) meets
%   still water of the depth hr downstream (x > xc) at t = 0.
%
%   hr > 0 gives the wet-bed Stoker solution: a rarefaction fan, a
%   constant middle state and a shock travelling into the downstream
%   water. hr == 0 gives the dry-bed Ritter solution with the front
%   travelling at 2*sqrt(gra*hl) and h = 0 ahead of it.
%
%   The time is clamped away from zero, so the self-similar solution
%   is returned in the t -> 0+ limit instead of NaN.
%
%   See Stoker (1957) and Zhao, Guo et al. (IJNMF 2014;75:815-834)
%   for the shock relations.
%
%   @param[in]  gra  gravity acceleration
%   @param[in]  hl   upstream (left) water depth
%   @param[in]  hr   downstream (right) water depth
%   @param[in]  xc   dam position
%   @param[in]  x    evaluation points
%   @param[in]  time evaluation time
%   @retval[out] h   water depth at x
%   @retval[out] u   horizontal velocity at x
%======================================================================
%> This function is part of the NDGOM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================

time = max( time, realmin ); % guard division by zero at time == 0
theta = ( x - xc ) / time;
sghl = sqrt( gra * hl );

% right state everywhere by default
h = ones( size( x ) ) * hr;
u = zeros( size( x ) );

if hr <= 0
    %> dry bed: the front travels at 2*c0
    s    = 2 * sghl;
    hm   = 0;
    um   = 0;
    sghm = s;
else
    %> wet bed: shock speed from the Rankine-Hugoniot relations
    s    = ShockSpeed( gra, hl, hr );
    hm   = WaterHeightMiddle( gra, hr, s );
    um   = VelocityMiddle( gra, hr, s );
    sghm = um - sqrt( gra * hm );
end

%> left state
ind    = theta < -sghl;
h( ind ) = hl;
u( ind ) = 0;

%> rarefaction fan: h = (2*c0 - theta)^2 / (9*gra), u = 2/3*(c0 + theta)
ind = ( theta >= -sghl ) & ( theta < sghm );
h( ind ) = ( 2*sghl - theta( ind ) ).^2 ./ ( 9*gra );
u( ind ) = 2/3 * ( sghl + theta( ind ) );

if hr > 0
    %> middle state (wet bed only)
    ind = ( theta >= sghm ) & ( theta < s );
    h( ind ) = hm;
    u( ind ) = um;
end

%> right state: h = hr and u = 0 beyond the shock (dry: 0 ahead)
end

function hm = WaterHeightMiddle( gra, hr, s )
hm = hr./2.*( sqrt( 1 + 8.*s.^2/gra/hr ) - 1 );
end% func

function um = VelocityMiddle( gra, hr, s )
um = s - gra.*hr./4./s.*( sqrt( 1 + 8.*s.^2/gra/hr ) + 1 );
end% func

function s = ShockSpeed( gra, hl, hr )
%SHOCKSPEED Determine the shock speed for the wet dam-break problem
%   Refer to Zhao and Guo et al. (2014) for more details.
%
%   [1] Zhao L, Guo B, et al. International Journal for Numerical Methods
%       in Fluids 2014;75:815-34.

TOLERR   = 1e-12;
s1       = 1e-12;
s2       = gra*( hr + hl );
BOUNDERR = abs( s2 - s1 );

s = ( s1 + s2 ) ./ 2;
while( BOUNDERR > TOLERR )
    y  = Func( gra, hl, hr, s );
    y1 = Func( gra, hl, hr, s1 );
    y2 = Func( gra, hl, hr, s2 );
    %> new bound
    if ( y*y1 >= 0 )
        s1 = s;
    elseif( y*y2 >= 0 )
        s2 = s;
    else
        error( 'getExactDamBreak1d:shockSpeedOutOfRange', ...
            'result %f = y(%f) is out of bound, [%f, %f]', y, s, y1, y2 );
    end
    s = ( s1 + s2 ) ./ 2;
    BOUNDERR = abs( s2 - s1 );
end% while
end% func

function y = Func( gra, hl, hr, s )
um = VelocityMiddle( gra, hr, s );
hm = WaterHeightMiddle( gra, hr, s );
y  = um + 2*sqrt( gra*hm ) - 2*sqrt( gra*hl );
end% func
