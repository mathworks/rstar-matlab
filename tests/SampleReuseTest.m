% Copyright 2026 The MathWorks, Inc.
classdef SampleReuseTest < matlab.unittest.TestCase
    %SampleReuseTest Keep automatic bounds automatic across actual model workflows.
    properties (TestParameter)
        modelName = {"LW2023", "HLW2023"}
    end
    methods (Test, TestTags = {'Shared', 'Unit'})
        function testFailedUpdateKeepsPreviousResult(testCase,modelName)
            data = quarterlyData(28);
            model = workflowModel(modelName,rstarOptions(modelName,Verbose=false));
            first = model.estimate(data(1:24,:));
            effective = model.EstimationOptions;
            model.FailStage = true;
            testCase.verifyError(@() model.estimate(data),"rstar:test:StageFailure");
            testCase.verifyEqual(model.Result,first);
            testCase.verifyEqual(model.EstimationOptions,effective);
            testCase.verifyEqual(model.Data,data(1:24,:));
        end
        function testNewVintageExtendsAutomaticEnd(testCase, modelName)
            data = quarterlyData(28);
            model = workflowModel(modelName, rstarOptions(modelName,Verbose=false));
            first = model.estimate(data(1:24,:));
            second = model.estimate(data);
            testCase.verifyTrue(isnat(model.Options.SampleStart));
            testCase.verifyTrue(isnat(model.Options.SampleEnd));
            testCase.verifyEqual(first.options.SampleEnd, data.Properties.RowTimes(24));
            testCase.verifyEqual(second.options.SampleEnd, data.Properties.RowTimes(28));
            testCase.verifyEqual(model.EstimationOptions.SampleEnd, data.Properties.RowTimes(28));
            for stageName = ["stage1", "stage2", "stage3"]
                testCase.verifyEqual(second.(stageName).options.SampleEnd, data.Properties.RowTimes(28));
                testCase.verifyEqual(second.(stageName).rows, 28);
            end
        end
        function testExplicitBoundsStayFixed(testCase, modelName)
            data = quarterlyData(28);
            options = rstarOptions(modelName, Verbose=false, ...
                SampleStart=data.Properties.RowTimes(9), SampleEnd=data.Properties.RowTimes(24));
            model = workflowModel(modelName, options);
            first = model.estimate(data(1:24,:));
            second = model.estimate(data);
            testCase.verifyEqual(second.options.SampleStart, first.options.SampleStart);
            testCase.verifyEqual(second.options.SampleEnd, first.options.SampleEnd);
            testCase.verifyEqual(second.stage1.rows, first.stage1.rows);
            testCase.verifyEqual(model.Options.SampleEnd, data.Properties.RowTimes(24));
        end
        function testAutomaticStartReResolvesWithEarlierData(testCase, modelName)
            data = quarterlyData(32);
            model = workflowModel(modelName, rstarOptions(modelName,Verbose=false));
            first = model.estimate(data(5:end,:));
            second = model.estimate(data);
            testCase.verifyEqual(second.options.SampleStart, first.options.SampleStart-calquarters(4));
            testCase.verifyTrue(isnat(model.Options.SampleStart));
        end
        function testChangedRequestedBoundsApplyOnNextRun(testCase, modelName)
            data = quarterlyData(28);
            model = workflowModel(modelName, rstarOptions(modelName,Verbose=false));
            first = model.estimate(data);
            model.Options.SampleStart = data.Properties.RowTimes(9);
            model.Options.SampleEnd = data.Properties.RowTimes(24);
            second = model.estimate(data);
            testCase.verifyEqual(second.options.SampleStart, data.Properties.RowTimes(9));
            testCase.verifyEqual(second.options.SampleEnd, data.Properties.RowTimes(24));
            testCase.verifyEqual(first.options.SampleEnd, data.Properties.RowTimes(end));
        end
    end
end
function model = workflowModel(name, options)
if name == "LW2023"
    model = LW2023WorkflowTestModel(options);
else
    model = HLW2023WorkflowTestModel(options);
end
end
function data = quarterlyData(count)
data = timetable(zeros(count,1), zeros(count,1), zeros(count,1), zeros(count,1), ...
    zeros(count,1), zeros(count,1), zeros(count,1), ...
    RowTimes=datetime(2018,1,1)+calquarters((0:count-1)'), ...
    VariableNames=["gdp.log","inflation","inflation.expectations", ...
    "interest","covid.ind","oil.price.inflation","import.price.inflation"]);
end
