% Copyright 2026 The MathWorks, Inc.

classdef LWStage2ObservationTest < matlab.unittest.TestCase
    %LWStage2ObservationTest Check production loadings against frozen R evidence.

    methods (Test, TestTags = {'LW', 'Unit'})
        function testOriginalMatchesFrozenRMatrix(testCase)
            fixture = loadFixture();
            actual = rstar.internal.lwStage2ObservationMatrix(fixture.parameters, false);

            testCase.verifySize(actual, [2, 4]);
            testCase.verifyEqual(actual, fixture.originalObservationMatrix, AbsTol=1e-14);
        end

        function testOriginalGrowthSlopeChangesISPrediction(testCase)
            fixture = loadFixture();
            parameters = fixture.parameters;
            baseline = rstar.internal.lwStage2ObservationMatrix(parameters, false);
            parameters(5) = parameters(5) + 0.25;
            changed = rstar.internal.lwStage2ObservationMatrix(parameters, false);
            state = [100; 99; 98; 0.8];

            % A 0.25 slope increase at quarterly growth 0.8 changes only the IS mean.
            testCase.verifyEqual(changed*state - baseline*state, [0.2; 0], AbsTol=1e-12);
        end

    end

    methods (Test, TestTags = {'LW2023', 'Unit'})
        function test2023MatrixRemainsUnchanged(testCase)
            fixture = loadFixture();
            actual = rstar.internal.lwStage2ObservationMatrix(fixture.parameters, true);

            testCase.verifySize(actual, [2, 6]);
            testCase.verifyEqual(actual, fixture.covidObservationMatrix, AbsTol=1e-14);
        end

        function test2023GrowthSlopeUsesLaggedGrowth(testCase)
            fixture = loadFixture();
            parameters = fixture.parameters;
            baseline = rstar.internal.lwStage2ObservationMatrix(parameters, true);
            parameters(5) = parameters(5) + 0.25;
            changed = rstar.internal.lwStage2ObservationMatrix(parameters, true);
            state = [100; 99; 98; 0.8; 0.4; 0.2];

            % The 2023 IS loading uses the average of growth lags, not current growth.
            testCase.verifyEqual(changed*state - baseline*state, [0.075; 0], AbsTol=1e-12);
        end
    end
end

function fixture = loadFixture()
fixtureFile = fullfile(fileparts(mfilename("fullpath")), "fixtures", ...
    "lw-stage2-observation-2019q2.json");
fixture = jsondecode(fileread(fixtureFile));
end
