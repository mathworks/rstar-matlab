% Copyright 2026 The MathWorks, Inc.

classdef KappaUtilitiesTest < matlab.unittest.TestCase
    %KappaUtilitiesTest Unit tests for shared kappa utilities.

    methods (Test, TestTags = {'Shared', 'Unit'})
        function testAppendKappaParameters(testCase)
            kappaInputs = rstar.CovidAdjustedOptions.defaultKappaInputs();
            [parameters, lowerBounds, upperBounds, schedule] = ...
                rstar.utils.appendKappaParameters([2, 3], [-Inf, -Inf], ...
                [Inf, Inf], 12, KappaInputs=kappaInputs, ...
                SampleStart=datetime(2020, 1, 1), UseKappa=true);

            testCase.verifyEqual(parameters, [2, 3, 1, 1, 1], AbsTol=0);
            testCase.verifyEqual(lowerBounds, [-Inf, -Inf, 1, 1, 1], AbsTol=0);
            testCase.verifyEqual(upperBounds, [Inf, Inf, Inf, Inf, Inf], AbsTol=0);
            testCase.verifyEqual(schedule, [0; 3; 3; 3; 4; 4; 4; 4; 5; 5; 5; 5], ...
                AbsTol=0);
        end

        function testAppendKappaParametersWhenDisabled(testCase)
            kappaInputs = rstar.CovidAdjustedOptions.defaultKappaInputs();
            [parameters, lowerBounds, upperBounds, schedule] = ...
                rstar.utils.appendKappaParameters(2, -Inf, Inf, 8, ...
                KappaInputs=kappaInputs, SampleStart=datetime(2020, 1, 1), ...
                UseKappa=false);

            testCase.verifyEqual(parameters, 2, AbsTol=0);
            testCase.verifyEqual(lowerBounds, -Inf, AbsTol=0);
            testCase.verifyEqual(upperBounds, Inf, AbsTol=0);
            testCase.verifyEqual(schedule, zeros(8, 1), AbsTol=0);
        end

        function testRejectsEachMissingScheduleVariable(testCase)
            inputs = rstar.CovidAdjustedOptions.defaultKappaInputs();
            for variableName = string(inputs.Properties.VariableNames)
                incomplete = removevars(inputs, variableName);
                testCase.verifyError(@() rstar.utils.appendKappaParameters( ...
                    2, -Inf, Inf, 8, KappaInputs=incomplete, ...
                    SampleStart=datetime(2020,1,1), UseKappa=true), ...
                    "rstar:utils:appendKappaParameters:MissingKappaInputs");
            end
        end

        function testSupportsExplicitPartialYearSchedule(testCase)
            kappaInputs = table("kappa2021Q2-Q3", datetime(2021, 4, 1), ...
                datetime(2021, 7, 1), 1, 1, Inf, ...
                VariableNames=["Name", "StartDate", "EndDate", "InitialValue", ...
                "LowerBound", "UpperBound"]);
            [parameters, ~, ~, schedule] = rstar.utils.appendKappaParameters( ...
                2, -Inf, Inf, 8, KappaInputs=kappaInputs, ...
                SampleStart=datetime(2021, 1, 1), UseKappa=true);

            testCase.verifyEqual(parameters, [2, 1], AbsTol=0);
            testCase.verifyEqual(schedule, [0; 2; 2; 0; 0; 0; 0; 0], AbsTol=0);
        end

        function testKappaValues(testCase)
            values = rstar.utils.kappaValues([0.5, 1.5], [0; 1; 2; 1]);

            testCase.verifyEqual(values, [1; 0.5; 1.5; 0.5], AbsTol=0);
        end

        function testClipsIntervalsToSampleAndSkipsInactiveRows(testCase)
            inputs = rstar.CovidAdjustedOptions.defaultKappaInputs();
            inputs.InitialValue = [2; 3; 4];
            inputs = inputs([3, 1, 2], :);
            [parameters, lower, upper, schedule] = rstar.utils.appendKappaParameters( ...
                [7; 8], [-Inf; -Inf], [Inf; Inf], 6, KappaInputs=inputs, ...
                SampleStart=datetime(2020, 7, 1), UseKappa=true);

            testCase.verifyEqual(parameters, [7; 8; 2; 3]);
            testCase.verifyEqual(lower, [-Inf; -Inf; 1; 1]);
            testCase.verifyEqual(upper, Inf(4,1));
            testCase.verifyEqual(schedule, [3; 3; 4; 4; 4; 4]);
        end

        function testPreservesInputParameterOrderAcrossCalendarYears(testCase)
            inputs = rstar.CovidAdjustedOptions.defaultKappaInputs();
            inputs.InitialValue = [2; 3; 4];
            inputs = inputs([3, 1, 2], :);
            [parameters, ~, ~, schedule] = rstar.utils.appendKappaParameters( ...
                [7; 8], [-Inf; -Inf], [Inf; Inf], 12, KappaInputs=inputs, ...
                SampleStart=datetime(2020, 1, 1), UseKappa=true);

            testCase.verifyEqual(parameters, [7; 8; 4; 2; 3]);
            testCase.verifyEqual(schedule, [0; 4; 4; 4; 5; 5; 5; 5; 3; 3; 3; 3]);
        end

        function testIncludesSingleQuarterIntervalEndpoints(testCase)
            inputs = rstar.CovidAdjustedOptions.defaultKappaInputs();
            inputs = inputs(1, :);
            inputs.StartDate = datetime(2020, 4, 1);
            inputs.EndDate = inputs.StartDate;
            [parameters, ~, ~, schedule] = rstar.utils.appendKappaParameters( ...
                2, -Inf, Inf, 1, KappaInputs=inputs, ...
                SampleStart=inputs.StartDate, UseKappa=true);

            testCase.verifyEqual(parameters, [2, 1]);
            testCase.verifyEqual(schedule, 2);
        end

        function testObservationNoise(testCase)
            noise = rstar.utils.observationNoise([0.5, 1.5], 2, 3, ...
                [0; 1; 2]);

            testCase.verifyEqual(noise{1}, diag([2, 3]), AbsTol=0);
            testCase.verifyEqual(noise{2}, diag([1, 1.5]), AbsTol=0);
            testCase.verifyEqual(noise{3}, diag([3, 4.5]), AbsTol=0);
        end

        function testObservationNoiseExpandsRepeatedAndEmptySchedules(testCase)
            schedule = [0; 1; 2; 1; 0; 2];
            noise = rstar.utils.observationNoise([0.5, 1.5], 2, 3, schedule);
            expected = {diag([2,3]); diag([1,1.5]); diag([3,4.5]); ...
                diag([1,1.5]); diag([2,3]); diag([3,4.5])};
            testCase.verifyEqual(noise, expected);
            emptyNoise = rstar.utils.observationNoise([0.5,1.5], 2, 3, zeros(0,1));
            testCase.verifySize(emptyNoise, [0,1]);
        end
    end
end
