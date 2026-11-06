% Copyright 2026 The MathWorks, Inc.

classdef LWStage3CovarianceTest < matlab.unittest.TestCase
    %LWStage3CovarianceTest Verify the actual estimator against R covariance evidence.

    properties
        Fixture
        Observations
        Regressors
        Data
    end

    methods (TestClassSetup)
        function estimateFixedSample(testCase)
            folder = fullfile(fileparts(mfilename("fullpath")), "fixtures");
            testCase.Fixture = jsondecode(fileread(fullfile(folder, ...
                "lw-stage3-covariance-2019q2.json")));
            testCase.Observations = readmatrix(fullfile(folder, "lw-stage3-2019q2-observations.csv"));
            testCase.Regressors = readmatrix(fullfile(folder, "lw-stage3-2019q2-regressors.csv"));
            testCase.Data = readtimetable(fullfile(folder, "lw-stage3-2019q2-input.csv"), ...
                RowTimes="date", VariableNamingRule="preserve");
        end
    end

    methods (Test, TestTags = {'LW', 'Integration'})
        function testOriginalMatchesConditionedRModel(testCase)
            options = rstarOptions("LW", Verbose=false, ...
                OptimizationOptions=rstar.utils.maximumLikelihoodOptions(UseParallel=false));
            stage = rstar.estimateLWStage(testCase.Data, options, false, 3, ...
                testCase.Fixture.lambdaG, testCase.Fixture.lambdaZ);
            [model, observations] = conditionedModel(stage, testCase.Fixture, ...
                testCase.Observations, testCase.Regressors, false);
            [filtered, logLikelihood] = filter(model, observations);
            smoothed = smooth(model, observations);

            testCase.verifyEqual(stage.filteredStates, filtered, AbsTol=1e-8);
            testCase.verifyEqual(stage.smoothedStates, smoothed, AbsTol=1e-8);
            testCase.verifyEqual(stage.logLikelihood, logLikelihood, AbsTol=1e-8);
        end

    end

    methods (Test, TestTags = {'LW2023', 'Integration'})
        function test2023RetainsIndependentInnovations(testCase)
            data = testCase.Data;
            data.("covid.ind") = zeros(height(data), 1);
            options = rstarOptions("LW2023", Verbose=false, UseKappa=false, ...
                EstimatePhi=false, FixedPhi=0, ...
                OptimizationOptions=rstar.utils.maximumLikelihoodOptions(UseParallel=false));
            stage = rstar.estimateLWStage(data, options, true, 3, ...
                testCase.Fixture.lambdaG, testCase.Fixture.lambdaZ);
            [model, observations] = conditionedModel(stage, testCase.Fixture, ...
                testCase.Observations, testCase.Regressors, true);
            [filtered, logLikelihood] = filter(model, observations);
            smoothed = smooth(model, observations);

            testCase.verifyEqual(stage.filteredStates, filtered, AbsTol=1e-8);
            testCase.verifyEqual(stage.smoothedStates, smoothed, AbsTol=1e-8);
            testCase.verifyEqual(stage.logLikelihood, logLikelihood, AbsTol=1e-8);
        end
    end
end

function [model, deflated] = conditionedModel(stage, fixture, observations, regressors, is2023)
% Condition on the estimator's parameters/initial distribution to isolate F2 from F3.
p = stage.theta;
reference = fixture.parameters;
A = fixture.transition;
C = fixture.observation';
C(1,2) = C(1,2)*p(1)/reference(1);
C(1,3) = C(1,3)*p(2)/reference(2);
C(1,4:5) = C(1,4:5)*(p(9)*p(3))/(reference(9)*reference(3));
C(1,6:7) = C(1,6:7)*p(3)/reference(3);
C(2,2) = C(2,2)*p(6)/reference(6);

regression = fixture.regression;
regression(1,1) = regression(1,1)*p(1)/reference(1);
regression(2,1) = regression(2,1)*p(2)/reference(2);
regression(3:4,1) = regression(3:4,1)*p(3)/reference(3);
regression(1,2) = regression(1,2)*p(6)/reference(6);
regression(5,2) = regression(5,2)*p(4)/reference(4);
regression(6,2) = regression(6,2)*p(5)/reference(5);
regression(7,2) = 1-p(4)-p(5);
regression(8,2) = regression(8,2)*p(7)/reference(7);
regression(9,2) = regression(9,2)*p(8)/reference(8);
deflated = observations-regressors*regression;

Q = fixture.covariance;
Q([1,4],[1,4]) = Q([1,4],[1,4])*(p(12)/reference(12))^2;
Q(6,6) = Q(6,6)*((p(10)/p(3))/(reference(10)/reference(3)))^2;
if is2023
    % The newer model adds explicit current states and uses independent shocks.
    C = [C(:,1:3), zeros(2,1), C(:,4:5), zeros(2,1), C(:,6:7)];
    A = [1,0,0,1,0,0,0,0,0; 1,0,0,0,0,0,0,0,0; 0,1,0,0,0,0,0,0,0; ...
         0,0,0,1,0,0,0,0,0; 0,0,0,1,0,0,0,0,0; 0,0,0,0,1,0,0,0,0; ...
         0,0,0,0,0,0,1,0,0; 0,0,0,0,0,0,1,0,0; 0,0,0,0,0,0,0,1,0];
    Q = diag([Q(1,1)-Q(1,4), 0, 0, Q(4,4), 0, 0, Q(6,6), 0, 0]);
end
% An independent spectral factor avoids reproducing the production B construction.
[vectors, values] = eig((Q+Q')/2);
B = vectors*diag(sqrt(max(diag(values), 0)));
D = diag(p(10:11));
model = ssm(A, B, C, D, Mean0=stage.initialState, Cov0=stage.initialCovariance);
end
