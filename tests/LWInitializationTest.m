% Copyright 2026 The MathWorks, Inc.

classdef LWInitializationTest < matlab.unittest.TestCase
    %LWInitializationTest Check original-LW initialization against R evidence.

    properties
        Fixture
        Stage3Fixture
        Observations
        Regressors
        Stage1
        Stage2
        Stage3
        AlternateConstraintStage1
        FullResult
        ReferenceSeries
        ReferenceLikelihoods
    end

    methods (TestClassSetup)
        function estimateFrozenSample(testCase)
            folder = fullfile(fileparts(mfilename("fullpath")),"fixtures");
            testCase.Fixture = jsondecode(fileread(fullfile(folder,"lw-initialization-2019q2.json")));
            testCase.Stage3Fixture = jsondecode(fileread(fullfile(folder,"lw-stage3-covariance-2019q2.json")));
            testCase.Observations = readmatrix(fullfile(folder,"lw-stage3-2019q2-observations.csv"));
            testCase.Regressors = readmatrix(fullfile(folder,"lw-stage3-2019q2-regressors.csv"));

            data = readtimetable('https://www.newyorkfed.org/medialibrary/media/research/economists/williams/data/Laubach_Williams_current_estimates.xlsx', ...
                'Sheet','input data', VariableNamingRule = 'preserve');
            data( data.Date > datetime(2019,4,1) , :) = [];
            data.("covid.ind") = [];

            options = rstarOptions("LW",Verbose=false, ...
                OptimizationOptions=rstar.utils.maximumLikelihoodOptions(UseParallel=false));
            testCase.FullResult = rstar("LW",options).estimate(data);
            testCase.Stage1 = testCase.FullResult.stage1;
            testCase.Stage2 = testCase.FullResult.stage2;
            testCase.Stage3 = testCase.FullResult.stage3;
            testCase.ReferenceSeries = readtable(fullfile(folder,"lw-original-2019q2-series.csv"));
            testCase.ReferenceLikelihoods = readtable(fullfile(folder,"lw-original-2019q2-likelihoods.csv"));
            options.PhillipsCurveLowerBound = 0.5;
            testCase.AlternateConstraintStage1 = rstar.estimateLWStage(data,options,false,1);
        end
    end

    methods (Test, TestTags = {'LW', 'Integration'})
        function testStage1UsesCandidateDependentGLS(testCase)
            stage = testCase.Stage1;
            [mean0,cov0,referenceModel] = referenceGLS(stage.theta,testCase.Fixture.stages(1), ...
                testCase.Observations,testCase.Regressors,1,1);
            testCase.verifyEqual(stage.initialState,mean0,AbsTol=1e-6);
            testCase.verifyEqual(stage.initialCovariance,cov0,AbsTol=1e-6);
            testCase.verifyEqual(stage.optimization.initialization,"gls");
            testCase.verifyFalse(isfield(stage.optimization,"preliminary"));
            testCase.verifySize(stage.filteredStates,[234,3]);
            [filtered,logLikelihood] = filterPhysical(referenceModel,mean0,cov0);
            testCase.verifyEqual(stage.filteredStates,filtered,AbsTol=1e-6);
            testCase.verifyEqual(stage.logLikelihood,logLikelihood,AbsTol=1e-7);
        end

        function testStage2UsesCandidateDependentGLS(testCase)
            stage = testCase.Stage2;
            [mean0,cov0,referenceModel] = referenceGLS(stage.theta,testCase.Fixture.stages(2), ...
                testCase.Observations,testCase.Regressors,2, ...
                testCase.FullResult.lambdaG/testCase.Stage3Fixture.lambdaG);
            testCase.verifyEqual(stage.initialState,mean0,AbsTol=1e-6);
            testCase.verifyEqual(stage.initialCovariance,cov0,AbsTol=1e-6);
            testCase.verifyEqual(stage.optimization.initialization,"gls");
            testCase.verifyFalse(isfield(stage.optimization,"preliminary"));
            [filtered,logLikelihood] = filterPhysical(referenceModel,mean0,cov0);
            testCase.verifyEqual(stage.filteredStates,filtered,AbsTol=1e-6);
            testCase.verifyEqual(stage.logLikelihood,logLikelihood,AbsTol=1e-7);
        end

        function testStage1IgnoresLaterStagePhillipsConstraint(testCase)
            testCase.verifyEqual(testCase.Stage1.theta,testCase.AlternateConstraintStage1.theta,AbsTol=1e-10);
            testCase.verifyEqual(testCase.Stage1.logLikelihood, ...
                testCase.AlternateConstraintStage1.logLikelihood,AbsTol=1e-10);
        end

        function testStage3UsesReferenceTrendFallback(testCase)
            stage = testCase.Stage3;
            testCase.verifyEqual(stage.initialState,testCase.Fixture.stage3FallbackMean,AbsTol=1e-8);
            testCase.verifyEqual(stage.optimization.initialization,"trend-fallback");
            p = stage.optimization.preliminaryParameters;
            Q = zeros(7);
            growthVariance = (testCase.FullResult.lambdaG*p(12))^2;
            Q(1,1) = p(12)^2+growthVariance;
            Q(1,4) = growthVariance;
            Q(4,1) = growthVariance;
            Q(4,4) = growthVariance;
            Q(6,6) = (testCase.FullResult.lambdaZ*p(10)/p(3))^2;
            F = testCase.Stage3Fixture.transition;
            expected = F*(0.2*eye(7))*F'+Q;
            testCase.verifyEqual(stage.initialCovariance,expected,AbsTol=1e-12);
        end

        function testFullPipelineMatchesFrozenRRun(testCase)
            result = testCase.FullResult;
            testCase.verifyEqual(result.lambdaG,testCase.Stage3Fixture.lambdaG,AbsTol=1e-5);
            testCase.verifyEqual(result.lambdaZ,testCase.Stage3Fixture.lambdaZ,AbsTol=1e-5);
            testCase.verifyEqual(result.stage3.rstarFiltered, ...
                testCase.ReferenceSeries.rstar_filtered,AbsTol=5e-4);
            testCase.verifyEqual(result.stage3.rstarSmoothed, ...
                testCase.ReferenceSeries.rstar_smoothed,AbsTol=5e-4);
            actualLikelihoods = [result.stage1.logLikelihood; ...
                result.stage2.logLikelihood;result.stage3.logLikelihood];
            testCase.verifyEqual(actualLikelihoods, ...
                testCase.ReferenceLikelihoods.log_likelihood,AbsTol=1e-3);
        end
    end
end

function [mean0,cov0,model] = referenceGLS(p,reference,observations,stage3Regressors,stageNumber,lambdaRatio)
% Independent whitened-QR GLS, using the R templates and shock-propagation covariance.
r = reference.parameters;
F = reference.transition;
C = reference.observation';
C(1,2) = C(1,2)*p(1)/r(1);
C(1,3) = C(1,3)*p(2)/r(2);
regression = reference.regression;
regression(1,1) = regression(1,1)*p(1)/r(1);
regression(2,1) = regression(2,1)*p(2)/r(2);
if stageNumber == 1
    C(2,2) = C(2,2)*p(5)/r(5);
    regression(1,2) = regression(1,2)*p(5)/r(5);
    regression(3,2) = p(3);
    regression(4,2) = p(4);
    regression(5,2) = 1-p(3)-p(4);
    regression(6,2) = p(6);
    regression(7,2) = p(7);
    regressors = stage3Regressors(:,[1,2,5,6,7,8,9]);
    Q = reference.covariance*(p(11)/r(11))^2;
    R = diag([p(9)^2,p(10)^2]);
    drift = [p(8);0;0];
    count = 4;
    denominator = 3;
else
    C(1,4) = C(1,4)*p(5)/r(5);
    C(2,2) = C(2,2)*p(8)/r(8);
    regression(1,2) = p(8);
    regression(3:4,1) = p(3)/2;
    regression(5,2) = p(6);
    regression(6,2) = p(7);
    regression(7,2) = 1-p(6)-p(7);
    regression(8,2) = p(9);
    regression(9,2) = p(10);
    regression(10,1) = p(4);
    regressors = [stage3Regressors,ones(size(observations,1),1)];
    Q = reference.covariance*(p(13)/r(13))^2;
    Q(4,4) = Q(4,4)*lambdaRatio^2;
    R = diag([p(11)^2,p(12)^2]);
    drift = zeros(4,1);
    count = 5;
    denominator = 6;
end
numberOfStates = size(F,1);
propagation = zeros(2*count,numberOfStates*(count-1));
design = zeros(2*count,numberOfStates);
for period = 0:count-1
    rows = 2*period+(1:2);
    design(rows,:) = C*F^period;
    for shock = 1:period
        columns = numberOfStates*(shock-1)+(1:numberOfStates);
        propagation(rows,columns) = C*F^(period-shock);
    end
end
omega = kron(eye(count),R)+propagation*kron(eye(count-1),Q)*propagation';
deflated = observations-regressors*regression;
response = reshape(deflated(1:count,:)',[],1)-propagation*repmat(drift,count-1,1);
factor = chol((omega+omega')/2,"lower");
whitenedDesign = factor\design;
mean0 = whitenedDesign\(factor\response);
residual = response-design*mean0;
cov0 = ((whitenedDesign'*whitenedDesign)\eye(numberOfStates))*sum(residual.^2)/denominator;
model = struct("F",F,"C",C,"Q",Q,"R",R,"Drift",drift,"Observations",deflated);
end

function [filtered,logLikelihood] = filterPhysical(model,mean0,cov0)
% Independent physical-state recursion, including the reference's first prediction.
observations = model.Observations;
filtered = zeros(size(observations,1),numel(mean0));
logLikelihood = 0;
for period = 1:size(observations,1)
    predictedMean = model.F*mean0+model.Drift;
    predictedCovariance = model.F*cov0*model.F'+model.Q;
    innovation = observations(period,:)'-model.C*predictedMean;
    variance = model.C*predictedCovariance*model.C'+model.R;
    gain = (predictedCovariance*model.C')/variance;
    mean0 = predictedMean+gain*innovation;
    cov0 = predictedCovariance-gain*model.C*predictedCovariance;
    filtered(period,:) = mean0';
    logLikelihood = logLikelihood-0.5*(size(observations,2)*log(2*pi)+ ...
        log(det(variance))+innovation'*(variance\innovation));
end
end
