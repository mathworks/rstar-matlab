classdef HLW2023Model < rstar.Model
    %HLW2023Model Published COVID-adjusted HLW-2023 model.
    %
    %   Copyright 2026 The MathWorks, Inc.

    properties (Constant, Access=private)
        RequiredPresampleQuarters = 4
    end

    methods

        function obj = HLW2023Model(options)
            %HLW2023Model Construct the HLW-2023 estimator.

            arguments
                options (1,1) rstar.HLW2023Options
            end

            obj@rstar.Model(options);
            obj.Name = "HLW2023";
        end

    end

    methods (Access = protected)

        function validateData(obj, data)
            requiredVariables = ["gdp.log", "inflation", ...
                "inflation.expectations", "interest", "covid.ind"];
            obj.validateRequiredVariables(data, requiredVariables);
        end

        function data = prepareData(obj, data)
            [data, obj.EstimationOptions] = rstar.utils.prepareQuarterlyData(data, obj.Options, ...
                obj.RequiredPresampleQuarters);
        end

        function stage = estimateStage1(obj, data)
            stage = estimateStage1HLW2023(data, obj.EstimationOptions);
        end

        function stage = estimateStage2(obj, data, lambdaG)
            stage = estimateStage2HLW2023(data, obj.EstimationOptions, lambdaG);
        end

        function stage = estimateStage3(obj, data, lambdaG, lambdaZ)
            stage = estimateStage3HLW2023(data, obj.EstimationOptions, lambdaG, lambdaZ);
        end
    end
end

% HLW-2023-only numerical implementation
function results = estimateStage1HLW2023(data, config)
%estimateStage1HLW2023 Estimate stage 1 of the COVID-adjusted HLW-2023 model.

arguments
    data table
    config (1,1) rstar.HLW2023Options = rstar.HLW2023Options
end

setup = prepareStageData(data, config, false);
numberOfPeriods = setup.numberOfPeriods;
covidIndicator = setup.covidIndicator;
isParameters = setup.isParameters;
phillipsParameters = setup.phillipsParameters;
initialState = setup.initialPotential;
observations = setup.observations;
regressors = [setup.regressors, setup.covidLags];

initialParameters = [isParameters(1:2)', phillipsParameters(1), ...
    phillipsParameters(3), 0.85, setup.isStandardDeviation, ...
    setup.phillipsStandardDeviation, 0.5, isParameters(3)];
lowerBounds = -inf(size(initialParameters));
upperBounds = inf(size(initialParameters));
lowerBounds(4) = config.PhillipsCurveLowerBound;

if ~config.EstimatePhi
    lowerBounds(9) = config.FixedPhi;
    upperBounds(9) = config.FixedPhi;
end
initialParameters = clip(initialParameters, lowerBounds, upperBounds);

[initialParameters, lowerBounds, upperBounds, kappaSchedule] = ...
    rstar.utils.appendKappaParameters(initialParameters, lowerBounds, ...
    upperBounds, numberOfPeriods, KappaInputs=config.KappaInputs, ...
    SampleStart=config.SampleStart, UseKappa=config.UseKappa);

covariance0 = 0.2 * eye(3);
[parameters, logLikelihood, filteredStates, smoothedStates, covariance0, optimization] = ...
    rstar.utils.fitStateSpace(observations, initialParameters, lowerBounds, ...
    upperBounds, covariance0, @(candidate, covariance) stage1ParameterMap( ...
    candidate, observations, regressors, initialState, covariance, ...
    kappaSchedule), OptimizationOptions=config.OptimizationOptions);

trendAdjustment = [(1:numberOfPeriods)', (0:numberOfPeriods-1)', ...
    (-1:numberOfPeriods-2)'] * parameters(5);
filteredStates = filteredStates + trendAdjustment;
smoothedStates = smoothedStates + trendAdjustment;

results.theta = parameters(:);
results.logLikelihood = logLikelihood;
results.filteredStates = filteredStates;
results.smoothedStates = smoothedStates;
results.potentialFiltered = filteredStates(:,1) / 100;
results.potentialSmoothed = smoothedStates(:,1) / 100;
results.outputGapFiltered = observations(:,1) - filteredStates(:,1) - ...
    parameters(9) * covidIndicator(5:end);
results.outputGapSmoothed = observations(:,1) - smoothedStates(:,1) - ...
    parameters(9) * covidIndicator(5:end);
results.initialState = initialState;
results.initialCovariance = covariance0;
results.kappaSchedule = kappaSchedule;
results.optimization = optimization;
results.initialParameters = initialParameters(:);

end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = stage1ParameterMap( ...
    parameters, observations, regressors, initialState, initialCovariance, kappaSchedule)
ay1 = parameters(1);
ay2 = parameters(2);
bpi = parameters(3);
by = parameters(4);
growth = parameters(5);
sigmaGap = parameters(6);
sigmaInflation = parameters(7);
sigmaPotential = parameters(8);
phi = parameters(9);

A = [1, 0, 0; 1, 0, 0; 0, 1, 0];
B = diag([sigmaPotential, 0, 0]);
C = [1, -ay1, -ay2; 0, -by, 0];
D = rstar.utils.observationNoise(parameters, sigmaGap, sigmaInflation, ...
    kappaSchedule);

regressionCoefficients = [ay1, by; ay2, 0; 0, bpi; 0, 1-bpi; ...
    phi, 0; -ay1 * phi, -by * phi; -ay2 * phi, 0];
adjustedObservations = observations;
adjustedRegressors = regressors;
timeIndex = (1:size(observations,1))';
adjustedObservations(:,1) = adjustedObservations(:,1) - timeIndex * growth;
adjustedRegressors(:,1) = adjustedRegressors(:,1) - (timeIndex - 1) * growth;
adjustedRegressors(:,2) = adjustedRegressors(:,2) - (timeIndex - 2) * growth;

Mean0 = initialState;
Cov0 = initialCovariance;
StateType = [2, 2, 2];
DeflateY = adjustedObservations - adjustedRegressors * regressionCoefficients;
end

function results = estimateStage2HLW2023(data, config, lambdaG)
%estimateStage2HLW2023 Estimate stage 2 of the COVID-adjusted HLW-2023 model.

arguments
    data table
    config (1,1) rstar.HLW2023Options
    lambdaG (1,1) double {mustBeFinite, mustBeNonnegative}
end

setup = prepareStageData(data, config, true);
d = setup.covidIndicator;
T = setup.numberOfPeriods;
is = setup.isParameters;
ph = setup.phillipsParameters;
Y = setup.observations;
X = [setup.regressors, ones(T,1), setup.covidLags];
xi0 = [setup.initialPotential; setup.initialGrowth];
theta0 = [is(1:4)', -is(3), ph(1), ph(3), ...
    setup.isStandardDeviation, setup.phillipsStandardDeviation, 0.5, is(5)];
lb = -inf(size(theta0));
ub = inf(size(theta0));
lb(7) = config.PhillipsCurveLowerBound;
ub(3) = config.ISCurveUpperBound;

if ~config.EstimatePhi
    lb(11) = config.FixedPhi;
    ub(11) = config.FixedPhi;
end
theta0 = clip(theta0, lb, ub);

[theta0, lb, ub, schedule] = rstar.utils.appendKappaParameters(theta0, lb, ub, ...
    T, KappaInputs=config.KappaInputs, SampleStart=config.SampleStart, ...
    UseKappa=config.UseKappa);
cov0 = .2 * eye(6);
[theta, logL, filtered, smoothed, cov0, optimization] = rstar.utils.fitStateSpace(Y, theta0, ...
    lb, ub, cov0, @(candidate, covariance) stage2Map(candidate, Y, X, ...
    lambdaG, xi0, covariance, schedule), OptimizationOptions=config.OptimizationOptions);
potential = [smoothed(1,[3, 2])'; smoothed(:,1)];
outputGap = 100 * setup.logOutput(3:end) - potential - theta(11) * d(3:end);

results.theta = theta(:);
results.logLikelihood = logL;
results.filteredStates = filtered;
results.smoothedStates = smoothed;
results.trendFiltered = 4 * filtered(:,4);
results.trendSmoothed = 4 * smoothed(:,4);
results.potentialSmoothed = potential;
results.outputGapSmoothed = outputGap;
results.outputGapFiltered = Y(:,1) - filtered(:,1) - theta(11) * d(5:end);
results.y = outputGap(3:end);
results.x = [ ...
    outputGap(2:end-1), ...
    outputGap(1:end-2), ...
    mean(X(:,3:4), 2), ...
    results.trendSmoothed, ...
    ones(T,1)];
results.kappaSchedule = schedule;
results.stage2InitialState = xi0;
results.initialCovariance = cov0;
results.optimization = optimization;
results.kappa = rstar.utils.kappaValues(theta, schedule);
results.initialParameters = theta0(:);

end

function setup = prepareStageData(data, config, includeRealRate)
%prepareStageData Share COVID-adjusted HLW starting fits and regressors.

logOutput = data.("gdp.log");
inflation = data.inflation;
covidIndicator = data.("covid.ind");
numberOfPeriods = numel(logOutput) - 4;
design = [ones(numel(logOutput),1), (1:numel(logOutput))'];
[~, outputResiduals, ~] = rstar.utils.ols(design, logOutput);
outputGap = 100 * outputResiduals;
realRate = [];
realRateLags = [];
if includeRealRate
    realRate = data.interest - data.("inflation.expectations");
    realRateLags = [realRate(4:end-1), realRate(3:end-2)];
end
[isParameters, isResiduals] = rstar.internal.initialCovidIS( ...
    outputGap, realRate, covidIndicator, config, 4);
isStandardDeviation = sqrt(sum(isResiduals.^2) / ...
    (numberOfPeriods - numel(isParameters)));
inflationLags = [inflation(4:end-1), ...
    mean([inflation(3:end-2), inflation(2:end-3), inflation(1:end-4)], 2)];
phillipsRegressors = [inflationLags, ...
    outputGap(4:end-1) - isParameters(end) * covidIndicator(4:end-1)];
[phillipsParameters, ~, phillipsStandardDeviation] = ...
    rstar.utils.ols(phillipsRegressors, inflation(5:end));

% prepareQuarterlyData guarantees four presample rows: SampleStart is row 5.
trend = hpfilter(logOutput, Smoothing=36000);
growth = diff(trend);
setup = struct("logOutput", logOutput, "covidIndicator", covidIndicator, ...
    "numberOfPeriods", numberOfPeriods, "isParameters", isParameters, ...
    "isStandardDeviation", isStandardDeviation, "phillipsParameters", phillipsParameters, ...
    "phillipsStandardDeviation", phillipsStandardDeviation, ...
    "observations", [100 * logOutput(5:end), inflation(5:end)], ...
    "regressors", [100 * logOutput(4:end-1), 100 * logOutput(3:end-2), realRateLags, inflationLags], ...
    "covidLags", [covidIndicator(5:end), covidIndicator(4:end-1), covidIndicator(3:end-2)], ...
    "initialPotential", 100 * trend(4:-1:2), "initialGrowth", 100 * growth(3:-1:1));
end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = ...
        stage2Map(parameters, observations, regressors, lambdaG, ...
        initialState, initialCovariance, kappaSchedule)
outputLag1 = parameters(1);
outputLag2 = parameters(2);
interestRateSlope = parameters(3);
intercept = parameters(4);
growthSlope = parameters(5);
inflationLagCoefficient = parameters(6);
phillipsSlope = parameters(7);
outputGapStd = parameters(8);
inflationStd = parameters(9);
potentialOutputStd = parameters(10);
phi = parameters(11);

A = [ ...
    1, 0, 0, 1, 0, 0
    1, 0, 0, 0, 0, 0
    0, 1, 0, 0, 0, 0
    0, 0, 0, 1, 0, 0
    0, 0, 0, 1, 0, 0
    0, 0, 0, 0, 1, 0];
B = diag([potentialOutputStd, 0, 0, lambdaG * potentialOutputStd, 0, 0]);
C = [1, -outputLag1, -outputLag2, 0, growthSlope / 2, growthSlope / 2
     0, -phillipsSlope, 0, 0, 0, 0];
D = rstar.utils.observationNoise(parameters, outputGapStd, inflationStd, ...
    kappaSchedule);
regressionCoefficients = [ ...
    outputLag1, phillipsSlope
    outputLag2, 0
    interestRateSlope / 2, 0
    interestRateSlope / 2, 0
    0, inflationLagCoefficient
    0, 1 - inflationLagCoefficient
    intercept, 0
    phi, 0
    -outputLag1 * phi, -phillipsSlope * phi
    -outputLag2 * phi, 0];

Mean0 = initialState;
Cov0 = initialCovariance;
StateType = [0, 0, 0, 2, 2, 2];
DeflateY = observations - regressors * regressionCoefficients;
end

function results = estimateStage3HLW2023(data, config, lambdaG, lambdaZ)
%estimateStage3HLW2023 Estimate stage 3 of the COVID-adjusted HLW-2023 model.

arguments
    data table
    config (1,1) rstar.HLW2023Options
    lambdaG (1,1) double {mustBeFinite, mustBeNonnegative}
    lambdaZ (1,1) double {mustBeFinite, mustBeNonnegative}
end
setup = prepareStageData(data, config, true);
d = setup.covidIndicator;
is = setup.isParameters;
ph = setup.phillipsParameters;
Y = setup.observations;
X = [setup.regressors, setup.covidLags];
xi0 = [setup.initialPotential; setup.initialGrowth; zeros(3,1)];
theta0 = [is(1:3)', ph(1), ph(3), ...
    setup.isStandardDeviation, setup.phillipsStandardDeviation, 0.7, is(5), 1];
lb = -inf(size(theta0));
ub = inf(size(theta0));
lb(5) = config.PhillipsCurveLowerBound;
ub(3) = config.ISCurveUpperBound;
if ~config.EstimatePhi
    lb(9) = config.FixedPhi;
    ub(9) = config.FixedPhi;
end
theta0 = clip(theta0, lb, ub);
[theta0, lb, ub, schedule] = rstar.utils.appendKappaParameters(theta0, lb, ub, ...
    setup.numberOfPeriods, KappaInputs=config.KappaInputs, SampleStart=config.SampleStart, ...
    UseKappa=config.UseKappa);
cov0 = .2 * eye(9);
[theta, logL, filtered, smoothed, cov0, optimization] = rstar.utils.fitStateSpace(Y, theta0, ...
    lb, ub, cov0, @(candidate, covariance) stage3Map(candidate, Y, X, ...
    lambdaG, lambdaZ, xi0, covariance, schedule), OptimizationOptions=config.OptimizationOptions);
trendFiltered = 4 * filtered(:,4);
trendSmoothed = 4 * smoothed(:,4);
zFiltered = filtered(:,7);
zSmoothed = smoothed(:,7);

results.theta = theta(:);
results.logLikelihood = logL;
results.filteredStates = filtered;
results.smoothedStates = smoothed;
results.trendFiltered = trendFiltered;
results.trendSmoothed = trendSmoothed;
results.zFiltered = zFiltered;
results.zSmoothed = zSmoothed;
results.rstarFiltered = theta(10) * trendFiltered + zFiltered;
results.rstarSmoothed = theta(10) * trendSmoothed + zSmoothed;
results.potentialFiltered = filtered(:,1) / 100;
results.potentialSmoothed = smoothed(:,1) / 100;
results.outputGapFiltered = Y(:,1) - filtered(:,1) - theta(9) * d(5:end);
results.outputGapSmoothed = Y(:,1) - smoothed(:,1) - theta(9) * d(5:end);
results.kappaSchedule = schedule;
results.stage3InitialState = xi0;
results.initialCovariance = cov0;
results.optimization = optimization;
results.initialParameters = theta0(:);
end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = ...
        stage3Map(parameters, observations, regressors, lambdaG, lambdaZ, ...
        initialState, initialCovariance, kappaSchedule)
outputLag1 = parameters(1);
outputLag2 = parameters(2);
interestRateSlope = parameters(3);
inflationLagCoefficient = parameters(4);
phillipsSlope = parameters(5);
outputGapStd = parameters(6);
inflationStd = parameters(7);
potentialOutputStd = parameters(8);
phi = parameters(9);
growthSlope = parameters(10);

A = [ ...
    1, 0, 0, 1, 0, 0, 0, 0, 0
    1, 0, 0, 0, 0, 0, 0, 0, 0
    0, 1, 0, 0, 0, 0, 0, 0, 0
    0, 0, 0, 1, 0, 0, 0, 0, 0
    0, 0, 0, 1, 0, 0, 0, 0, 0
    0, 0, 0, 0, 1, 0, 0, 0, 0
    0, 0, 0, 0, 0, 0, 1, 0, 0
    0, 0, 0, 0, 0, 0, 1, 0, 0
    0, 0, 0, 0, 0, 0, 0, 1, 0];
B = diag([potentialOutputStd, 0, 0, lambdaG * potentialOutputStd, 0, 0, ...
    lambdaZ * outputGapStd / interestRateSlope, 0, 0]);
C = [ ...
    1, -outputLag1, -outputLag2, 0, -2 * growthSlope * interestRateSlope, ...
    -2 * growthSlope * interestRateSlope, 0, -interestRateSlope / 2, ...
    -interestRateSlope / 2
    0, -phillipsSlope, 0, 0, 0, 0, 0, 0, 0];
D = rstar.utils.observationNoise(parameters, outputGapStd, inflationStd, ...
    kappaSchedule);
regressionCoefficients = [ ...
    outputLag1, phillipsSlope
    outputLag2, 0
    interestRateSlope / 2, 0
    interestRateSlope / 2, 0
    0, inflationLagCoefficient
    0, 1 - inflationLagCoefficient
    phi, 0
    -outputLag1 * phi, -phillipsSlope * phi
    -outputLag2 * phi, 0];

Mean0 = initialState;
Cov0 = initialCovariance;
StateType = [0, 0, 0, 2, 2, 2, 0, 0, 0];
DeflateY = observations - regressors * regressionCoefficients;
end
