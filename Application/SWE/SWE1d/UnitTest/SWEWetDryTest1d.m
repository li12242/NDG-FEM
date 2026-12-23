%======================================================================
%> @brief Unit tests for the 1d wet/dry classification.
%>
%> The wet/dry status of each cell is updated by matUpdateWetDryState
%> (called from initPhysFromOptions during construction). With the initial depth
%> h(x) = max(0, 0.5 - x) on [-1, 1] the mesh contains
%>   * wet cells (all nodes h > hmin),
%>   * dry cells (all nodes h < hmin) and
%>   * a partially wet cell straddling x = 0.5, which must be
%>     classified as the dam-break type since max(h + z) > max(z).
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
classdef SWEWetDryTest1d < matlab.unittest.TestCase

    properties
        %> test solver
        solver
    end

    properties (MethodSetupParameter)
        %> polynomial order of the mesh
        order = {1, 2}
    end

    methods (TestMethodSetup)
        function buildSolver(testCase, order)
            testCase.solver = WetDryTestSolver1d( order, 8 );
        end
    end

    methods (Test)
        function testWetCellClassification(testCase)
            sol = testCase.solver;
            for m = 1:sol.Nmesh
                h = sol.fphys{m}(:,:,1);
                mesh = sol.meshUnion(m);
                wet = double( mesh.EToR == int8(enumSWERegion.Wet) );
                expected = double( all(h > sol.hmin, 1)' );
                testCase.verifyEqual( wet, expected, ...
                    'fully wet cells must be classified as Wet' );
            end
        end

        function testDryCellClassification(testCase)
            sol = testCase.solver;
            for m = 1:sol.Nmesh
                h = sol.fphys{m}(:,:,1);
                mesh = sol.meshUnion(m);
                dry = double( mesh.EToR == int8(enumSWERegion.Dry) );
                expected = double( all(h < sol.hmin, 1)' );
                testCase.verifyEqual( dry, expected, ...
                    'fully dry cells must be classified as Dry' );
            end
        end

        function testPartialWetCellClassification(testCase)
            sol = testCase.solver;
            for m = 1:sol.Nmesh
                h = sol.fphys{m}(:,:,1);
                mesh = sol.meshUnion(m);
                % cells that are neither fully wet nor fully dry
                pwet = ~( all(h > sol.hmin, 1) | all(h < sol.hmin, 1) )';
                % max(h + z) > max(z) holds, so all partially wet cells
                % must be of the dam-break type
                expected = repmat( int8(enumSWERegion.PartialWetDamBreak), ...
                    sum(pwet), 1 );
                actual = mesh.EToR(pwet);
                actual = actual(:);
                testCase.verifyEqual( actual, expected, ...
                    'partially wet cells must be PartialWetDamBreak' );
                % at least one partially wet cell exists
                testCase.verifyTrue( any(pwet), ...
                    'the initial field must contain a partially wet cell' );
            end
        end
    end
end
