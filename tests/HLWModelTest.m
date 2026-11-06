% Copyright 2026 The MathWorks, Inc.

classdef HLWModelTest < matlab.unittest.TestCase
    %HLWModelTest Integration tests for the original HLW model.

    methods (Test, TestTags = {'HLW', 'Integration'})
        function testReturnsNonnegativeScaleParameters(testCase)
            files = setupPublishedData;
            data = readtimetable(files.HLW, Sheet="US input data", RowTimes="date", ...
                VariableNamingRule="preserve", TextType="string");

            optimizationOptions = rstar.utils.maximumLikelihoodOptions( ...
                Algorithm="interior-point");
            opts = rstarOptions("HLW", Verbose=false, ...
                OptimizationOptions=optimizationOptions);
            result = rstar("HLW", opts).estimate(data);

            testCase.verifyGreaterThanOrEqual(result.stage1.theta(6:8), 0);
            testCase.verifyGreaterThanOrEqual(result.stage2.theta(8:10), 0);
            testCase.verifyGreaterThanOrEqual(result.stage3.theta(6:8), 0);
            testCase.verifyTrue(isfield(result.stage1.optimization, "preliminary"));
            testCase.verifyTrue(isfield(result.stage2.optimization, "preliminary"));
            testCase.verifyTrue(isfield(result.stage3.optimization, "preliminary"));
            testCase.verifyTrue(isfield(result.stage1.optimization, "final"));
            testCase.verifyTrue(isfield(result.stage2.optimization, "final"));
            testCase.verifyTrue(isfield(result.stage3.optimization, "final"));
            trend = hpfilter(data.("gdp.log"), Smoothing=36000);
            expectedInitialState = [100*trend(4:-1:2); 100*(trend(4)-trend(3))];
            testCase.verifyEqual(result.stage2.xi0, expectedInitialState, AbsTol=1e-10);

            stage = result.stage1;
            numberOfPeriods = height(data) - 4;
            trend = [(1:numberOfPeriods)', (0:numberOfPeriods-1)', ...
                (-1:numberOfPeriods-2)'] * stage.theta(5);
            % The legacy R initial mean is retained in detrended coordinates.
            verifyStage1AgainstReference(testCase, stage, data, trend);
        end
    end
end

function verifyStage1AgainstReference(testCase, stage, data, trend)
p = stage.theta;
T = height(data) - 4;
Y = [100 * data.("gdp.log")(5:end), data.inflation(5:end)];
X = [100 * data.("gdp.log")(4:end-1), 100 * data.("gdp.log")(3:end-2), ...
    data.inflation(4:end-1), ...
    (data.inflation(3:end-2) + data.inflation(2:end-3) + data.inflation(1:end-4))/3];
Y(:,1) = Y(:,1) - (1:T)' * p(5);
X(:,1:2) = X(:,1:2) - trend(:,2:3);
regression = [p(1), p(4); p(2), 0; 0, p(3); 0, 1-p(3)];
model = ssm([1,0,0;1,0,0;0,1,0], diag([p(8),0,0]), ...
    [1,-p(1),-p(2);0,-p(4),0], diag(p(6:7)), ...
    Mean0=stage.xi0, Cov0=stage.Cov0, StateType=[2,2,2]);
[filtered, likelihood] = filter(model, Y-X*regression);
smoothed = smooth(model, Y-X*regression);
testCase.verifyEqual(stage.States.filtered, filtered+trend, AbsTol=1e-8);
testCase.verifyEqual(stage.States.smoothed, smoothed+trend, AbsTol=1e-8);
testCase.verifyEqual(stage.logLikelihood, likelihood, AbsTol=1e-8);
testCase.verifyEqual(stage.potentialFiltered, stage.States.filtered(:,1)/100, AbsTol=1e-12);
testCase.verifyEqual(stage.potentialSmoothed, stage.States.smoothed(:,1)/100, AbsTol=1e-12);
testCase.verifyEqual(stage.outputGapFiltered, ...
    100*data.("gdp.log")(5:end)-stage.States.filtered(:,1), AbsTol=1e-10);
testCase.verifyEqual(stage.outputGapSmoothed, ...
    100*data.("gdp.log")(5:end)-stage.States.smoothed(:,1), AbsTol=1e-10);
oldLambda = rstar.utils.expwaldstat(4*diff(smoothed(:,1)), ones(T-1,1));
newLambda = rstar.utils.expwaldstat(400*diff(stage.potentialSmoothed), ones(T-1,1));
testCase.verifyEqual(newLambda, oldLambda, AbsTol=1e-9);
end
