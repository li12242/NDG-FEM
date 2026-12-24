classdef ExactDamBreakTest < matlab.unittest.TestCase
%EXACTDAMBREAKTEST Regression of the exact dam-break Riemann solution
%   The shared getExactDamBreak1d covers the dry-bed (Ritter) and the
%   wet-bed (Stoker) limit. The checks are independent of the shock
%   solver inside: the Riemann invariant across the rarefaction fan,
%   the Rankine-Hugoniot relations across the extracted shock, the
%   total-mass conservation and the wet -> dry limit.

    properties ( Constant )
        gra = 9.81
        hl  = 10
        hr  = 2
        xc  = 500
    end

    properties ( TestParameter )
        time = { 0.5, 1, 3.7 }
    end

    methods ( Test )

        function testDryBedRiemannInvariant( testCase, time )
            %> u + 2*sqrt(g*h) = 2*sqrt(g*hl) across the fan
            x  = linspace( 100, 900, 200001 )';
            [ h, u ] = getExactDamBreak1d( testCase.gra, testCase.hl, 0, ...
                testCase.xc, x, time );
            c0 = sqrt( testCase.gra * testCase.hl );
            %> interior of the fan (avoid the edges)
            theta  = ( x - testCase.xc ) / time;
            ind    = ( theta > -0.9*c0 ) & ( theta < 1.7*c0 );
            verifyTrue( testCase, any( ind ), 'fan sample window is empty' );
            ri = u( ind ) + 2*sqrt( testCase.gra * h( ind ) );
            testCase.verifyLessThanOrEqual( max( abs( ri - 2*c0 ) ), 1e-10, ...
                'Riemann invariant u + 2*sqrt(g*h) must stay 2*c0 in the fan' );
        end

        function testDryBedFrontAndBounds( testCase, time )
            x  = linspace( 100, 900, 200001 )';
            [ h, u ] = getExactDamBreak1d( testCase.gra, testCase.hl, 0, ...
                testCase.xc, x, time );
            testCase.verifyGreaterThanOrEqual( min( h( : ) ), -1e-12, ...
                'depth must be non-negative' );
            testCase.verifyLessThanOrEqual( max( h( : ) ), testCase.hl + 1e-12, ...
                'depth must not exceed the left state' );
            testCase.verifyGreaterThanOrEqual( min( u( : ) ), -1e-12, ...
                'dry-bed velocity must be non-negative' );
            c0 = sqrt( testCase.gra * testCase.hl );
            testCase.verifyLessThanOrEqual( max( u( : ) ), 2*c0 + 1e-10, ...
                'velocity must not exceed the front speed 2*c0' );
            %> ahead of the front: h = 0
            xf = testCase.xc + 2*c0 * time;
            ind = ( x > xf + 1e-6 );
            verifyTrue( testCase, any( ind ), 'front window is empty' );
            testCase.verifyLessThanOrEqual( max( h( ind ) ), 0, ...
                'depth must vanish ahead of the dry front' );
        end

        function testWetBedRankineHugoniot( testCase, time )
            %> extract the shock and the middle state from the solution
            x  = linspace( 100, 900, 2000001 )';
            [ h, u ] = getExactDamBreak1d( testCase.gra, testCase.hl, testCase.hr, ...
                testCase.xc, x, time );
            dh = diff( h );
            [~, is] = min( dh );           %> strongest drop = the shock
            is = is + 1;
            xs = ( x( is ) + x( is - 1 ) ) / 2;
            s  = ( xs - testCase.xc ) / time;
            hm = h( is - 2 );
            um = u( is - 2 );
            testCase.verifyGreaterThan( hm, testCase.hr, ...
                'the middle state must be deeper than the right state' );
            testCase.verifyLessThan( hm, testCase.hl, ...
                'the middle state must be shallower than the left state' );
            %> mass: s*(hm - hr) = hm*um
            lhs = s * ( hm - testCase.hr );
            rhs = hm * um;
            testCase.verifyLessThanOrEqual( abs( lhs - rhs ) / rhs, 1e-3, ...
                'Rankine-Hugoniot mass relation must hold across the shock' );
            %> momentum: s*hm*um = hm*um^2 + g/2*(hm^2 - hr^2)
            lhs = s * hm * um;
            rhs = hm * um^2 + testCase.gra/2 * ( hm^2 - testCase.hr^2 );
            testCase.verifyLessThanOrEqual( abs( lhs - rhs ) / rhs, 1e-3, ...
                'Rankine-Hugoniot momentum relation must hold across the shock' );
        end

        function testWetBedTotalMass( testCase, time )
            %> the exact solution conserves the total mass
            x  = linspace( 100, 900, 2000001 )';
            h  = getExactDamBreak1d( testCase.gra, testCase.hl, testCase.hr, ...
                testCase.xc, x, time );
            h0 = testCase.hl * ( x < testCase.xc ) + ...
                 testCase.hr * ( x > testCase.xc );
            massErr = trapz( x, h - h0 );
            %> the trapz error at the shock step is O(dx*dh/2) ~ 2e-3
            testCase.verifyLessThanOrEqual( abs( massErr ), 5e-3, ...
                'the total mass of the exact solution must be conserved' );
        end

        function testWetBedConvergesToDryBed( testCase )
            %> hr -> 0+: the wet solution approaches the dry one away
            %> from the front (left state and the first half of the fan)
            time = 1;
            x  = linspace( 100, 900, 200001 )';
            [ hWet, uWet ] = getExactDamBreak1d( testCase.gra, testCase.hl, 1e-8, ...
                testCase.xc, x, time );
            [ hDry, uDry ] = getExactDamBreak1d( testCase.gra, testCase.hl, 0, ...
                testCase.xc, x, time );
            c0 = sqrt( testCase.gra * testCase.hl );
            theta = ( x - testCase.xc ) / time;
            ind = ( theta > -0.9*c0 ) & ( theta < 0.5*c0 );
            verifyTrue( testCase, any( ind ), 'limit window is empty' );
            testCase.verifyLessThanOrEqual( max( abs( hWet( ind ) - hDry( ind ) ) ), ...
                1e-4, 'the wet fan must approach the dry fan as hr -> 0' );
            testCase.verifyLessThanOrEqual( max( abs( uWet( ind ) - uDry( ind ) ) ), ...
                1e-4, 'the wet velocity must approach the dry one as hr -> 0' );
        end

        function testZeroTimeGuard( testCase )
            %> time = 0 must return the initial step, not NaN
            x  = [ 100, 400, 499, 501, 600, 900 ]';
            [ h, u ] = getExactDamBreak1d( testCase.gra, testCase.hl, testCase.hr, ...
                testCase.xc, x, 0 );
            nl = nnz( x < testCase.xc );
            nr = nnz( x > testCase.xc );
            testCase.verifyEqual( h( x < testCase.xc ), repmat( testCase.hl, nl, 1 ), ...
                'the left state must come back at t -> 0+' );
            testCase.verifyEqual( h( x > testCase.xc ), repmat( testCase.hr, nr, 1 ), ...
                'the right state must come back at t -> 0+' );
            testCase.verifyEqual( u, zeros( size( u ) ), ...
                'the velocity must vanish at t -> 0+' );
            testCase.verifyFalse( any( isnan( h( : ) ) ), 'h must stay finite' );
            testCase.verifyFalse( any( isnan( u( : ) ) ), 'u must stay finite' );
        end
    end
end
