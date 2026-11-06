% Copyright 2026 The MathWorks, Inc.
classdef ResultContractTest < matlab.unittest.TestCase
    methods (Test,TestTags={'Shared','Unit'})
        function testStage2SeriesIsAlignedWithoutChangingLegacyValues(testCase)
            count = 12;
            data = timetable(zeros(count,1), ...
                RowTimes=datetime(2000,1,1)+calquarters((0:count-1)'), ...
                VariableNames="gdp.log");
            filtered = repmat([100,99,98,.2,.1,.1],4,1);
            stage = struct("theta",zeros(14,1),"filteredStates",filtered,"smoothedStates",filtered, ...
                "initialState",zeros(6,1),"initialCovariance",eye(6), ...
                "potentialSmoothed",(95:100)',"outputGapFiltered",ones(4,1), ...
                "outputGapSmoothed",(1:6)',"trendFiltered",ones(4,1),"trendSmoothed",ones(4,1));
            actual = rstar.internal.describeStage(stage,data,"LW2023",2);
            testCase.verifyEqual(actual.potentialSmoothed,stage.potentialSmoothed);
            testCase.verifyEqual(height(actual.series),4);
            testCase.verifyEqual(actual.series.Date,data.Properties.RowTimes(9:end));
            testCase.verifyEqual(actual.series.potentialSmoothed,ones(4,1));
            testCase.verifyEqual(actual.series.outputGapSmoothed,(3:6)');
            testCase.verifyEqual(numel(actual.parameterNames),14);
            testCase.verifyEqual(actual.stateNames,["potential","potentialLag1","potentialLag2", ...
                "growth","growthLag1","growthLag2"]);
        end
        function testHlwInitialMeanHasPhysicalUnits(testCase)
            data = timetable(zeros(12,1), ...
                RowTimes=datetime(2000,1,1)+calquarters((0:11)'),VariableNames="value");
            stage = struct("theta",[zeros(4,1);.5;zeros(3,1)], ...
                "States",struct("filtered",ones(8,3),"smoothed",ones(8,3)), ...
                "xi0",[100;99;98],"Cov0",eye(3), ...
                "outputGapFiltered",ones(8,1),"outputGapSmoothed",ones(8,1));
            actual = rstar.internal.describeStage(stage,data,"HLW",1);
            testCase.verifyEqual(actual.initialMean,[100;98.5;97]);
            testCase.verifyEqual(actual.xi0,stage.xi0);
            testCase.verifyEqual(actual.dates,data.Properties.RowTimes(5:end));
            testCase.verifyEqual(actual.stateEstimates,stage.States);
        end
    end
end
