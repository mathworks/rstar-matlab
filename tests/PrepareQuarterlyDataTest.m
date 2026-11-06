% Copyright 2026 The MathWorks, Inc.

classdef PrepareQuarterlyDataTest < matlab.unittest.TestCase
    %PrepareQuarterlyDataTest Unit tests for shared 2023 sample preparation.

    methods (Test, TestTags = {'Shared', 'Unit'})
        function testInfersSampleBounds(testCase)
            data = quarterlyData(2018, 24);
            options = rstar.LW2023Options();

            [actual, actualOptions] = rstar.utils.prepareQuarterlyData(data, options, 8);

            testCase.verifyEqual(actualOptions.SampleStart, datetime(2020, 1, 1));
            testCase.verifyEqual(actualOptions.SampleEnd, datetime(2023, 10, 1));
            testCase.verifyEqual(actual.Properties.RowTimes(1), datetime(2018, 1, 1));
            testCase.verifyEqual(actual.Properties.RowTimes(end), datetime(2023, 10, 1));
        end

        function testRetainsTimetableRowTimes(testCase)
            data = quarterlyData(2018, 24);
            options = rstar.LW2023Options(SampleStart=datetime(2020, 1, 1));

            actual = rstar.utils.prepareQuarterlyData(data, options, 8);

            testCase.verifyClass(actual, "timetable");
            testCase.verifyEqual(actual.Properties.RowTimes(1), datetime(2018, 1, 1));
        end

        function testSupportsFourQuarterPresample(testCase)
            data = quarterlyData(2020, 13);
            options = rstar.HLW2023Options(SampleStart=datetime(2021, 1, 1));

            actual = rstar.utils.prepareQuarterlyData(data, options, 4);

            testCase.verifyEqual(actual.Properties.RowTimes(1), datetime(2020, 1, 1));
            testCase.verifyEqual(actual.Properties.RowTimes(5), datetime(2021, 1, 1));
        end

        function testAppliesExplicitSampleEnd(testCase)
            data = quarterlyData(2018, 24);
            options = rstar.HLW2023Options(SampleStart=datetime(2020, 1, 1), ...
                SampleEnd=datetime(2022, 1, 1));

            actual = rstar.utils.prepareQuarterlyData(data, options, 8);

            testCase.verifyEqual(actual.Properties.RowTimes(end), datetime(2022, 1, 1));
            testCase.verifySize(actual, [17, 1]);
        end

        function testRejectsIrregularDates(testCase)
            data = timetable([1; 2; 3], ...
                RowTimes=[datetime(2018, 1, 1); datetime(2018, 4, 1); ...
                datetime(2018, 10, 1)], VariableNames="value");
            options = rstar.HLW2023Options(SampleStart=datetime(2020, 1, 1));

            testCase.verifyError(@() rstar.utils.prepareQuarterlyData(data, options, 8), ...
                "rstar:utils:prepareQuarterlyData:IrregularDates");
        end

        function testExplicitSelectionIncludesBothEndpoints(testCase)
            data = quarterlyData(2018, 24);
            for modelName = ["LW2023", "HLW2023"]
                presample = 4 + 4*(modelName == "LW2023");
                options = rstarOptions(modelName, SampleStart=datetime(2020,1,1), ...
                    SampleEnd=datetime(2022,1,1));
                actual = rstar.utils.prepareQuarterlyData(data, options, presample);
                firstDate = options.SampleStart - calquarters(presample);
                expected = data(isbetween(data.Properties.RowTimes, firstDate, options.SampleEnd), :);

                testCase.verifyEqual(actual, expected);
                testCase.verifyEqual(actual.Properties.RowTimes(1), firstDate);
                testCase.verifyEqual(actual.Properties.RowTimes(end), options.SampleEnd);
                testCase.verifyEqual(actual.Properties.RowTimes(presample+1), options.SampleStart);
            end
        end

        function testRejectsTables(testCase)
            data = table((1:20)', VariableNames="value");
            options = rstar.LW2023Options(SampleStart=datetime(2020, 1, 1));

            testCase.verifyError(@() rstar.utils.prepareQuarterlyData(data, options, 8), ...
                "MATLAB:validation:UnableToConvert");
        end
    end
end

function data = quarterlyData(startYear, numberOfPeriods)
dates = datetime(startYear, 1, 1) + calquarters((0:numberOfPeriods-1)');
data = timetable((1:numberOfPeriods)', RowTimes=dates, VariableNames="value");
end
