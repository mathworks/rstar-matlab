function stage = estimateLWStage(data, options, usesCovidAdjustments, stageNumber, lambdaG, lambdaZ)
%estimateLWStage Estimate one stage of a Laubach-Williams specification.
%
%   The shared rstar.Model workflow invokes this dispatcher once for each
%   stage. Shared stage implementations and internal mapping helpers keep
%   the original and COVID-adjusted LW model differences explicit.
%
%   Copyright 2026 The MathWorks, Inc.

arguments
    data timetable
    options (1, 1) rstar.Options
    usesCovidAdjustments (1, 1) logical
    stageNumber (1, 1) double {mustBeInteger, mustBeGreaterThanOrEqual(stageNumber, 1), mustBeLessThanOrEqual(stageNumber, 3)}
    lambdaG (1, 1) double {mustBeFinite, mustBeNonnegative} = 0
    lambdaZ (1, 1) double {mustBeFinite, mustBeNonnegative} = 0
end

if usesCovidAdjustments && options.EstimatePhi && all(data.("covid.ind")(7:end) == 0)
    options.EstimatePhi = false;
    options.FixedPhi = 0;
end
switch stageNumber
    case 1
        stage = estimateStage1(data, options, usesCovidAdjustments);
    case 2
        stage = estimateStage2(data, options, usesCovidAdjustments, lambdaG);
    case 3
        stage = estimateStage3(data, options, usesCovidAdjustments, lambdaG, lambdaZ);
end
end

function results = estimateStage1(data, options, usesCovidAdjustments)
%estimateStage1 Fit constant-growth potential output.
setup = prepareStageData(data, options, usesCovidAdjustments, false);
numberOfPeriods = setup.numberOfPeriods;
isParameters = setup.isParameters;
phillipsParameters = setup.phillipsParameters;
observations = setup.observations;
regressors = [setup.outputLags, setup.inflationLags, setup.priceInflation];

% Stage-specific parameter order and constraints.
initialParameters = [isParameters(1:2)', phillipsParameters(1:2)', ...
    phillipsParameters(4:6)', 0.85, setup.isStandardDeviation, ...
    setup.phillipsStandardDeviation, 0.5];
phiIndex = [];
if usesCovidAdjustments
    regressors = [regressors, setup.covidLags];
    initialParameters = [initialParameters, isParameters(end)];
    phiIndex = 12;
end
[initialParameters, lowerBounds, upperBounds, kappaSchedule] = parameterBounds( ...
    initialParameters, options, usesCovidAdjustments, 1, numberOfPeriods, phiIndex);

% Fit and restore physical potential-output levels.
if usesCovidAdjustments
    potentialTrend = 100 * hpfilter(setup.logOutput(5:end), Smoothing=36000);
    initialState = potentialTrend(4:-1:2);
    [parameters, logLikelihood, filteredStates, smoothedStates, initialCovariance, optimization] = ...
        rstar.utils.fitStateSpace(observations, initialParameters, lowerBounds, upperBounds, ...
        0.2 * eye(3), @(parameters, covariance) stage1Map(parameters, observations, ...
        regressors, initialState, covariance, kappaSchedule, true), ...
        OptimizationOptions=options.OptimizationOptions);
    trendAdjustment = [(1:numberOfPeriods)', (0:numberOfPeriods-1)', ...
        (-1:numberOfPeriods-2)'] * parameters(8);
    filteredStates = filteredStates + trendAdjustment;
    smoothedStates = smoothedStates + trendAdjustment;
else
    [parameters, logLikelihood, filteredStates, smoothedStates, initialState, initialCovariance, optimization] = ...
        fitOriginalLW(observations, initialParameters, lowerBounds, upperBounds, ...
        @(parameters) stage1Map(parameters, observations, regressors, [], [], kappaSchedule, false), ...
        struct("Stage", 1, "OptimizationOptions", options.OptimizationOptions));
end

% Preserve the public result fields and their units.
covidPhi = phi(parameters, phiIndex);
results = struct("theta", parameters(:), "logLikelihood", logLikelihood, ...
    "filteredStates", filteredStates, "smoothedStates", smoothedStates, ...
    "potentialFiltered", filteredStates(:, 1) / 100, ...
    "potentialSmoothed", smoothedStates(:, 1) / 100, ...
    "outputGapFiltered", observations(:, 1) - filteredStates(:, 1) - covidPhi * setup.covidLags(:, 1), ...
    "outputGapSmoothed", observations(:, 1) - smoothedStates(:, 1) - covidPhi * setup.covidLags(:, 1), ...
    "initialState", initialState, "initialCovariance", initialCovariance, ...
    "kappaSchedule", kappaSchedule, "initialParameters", initialParameters(:), ...
    "optimization", optimization);
end

function results = estimateStage2(data, options, usesCovidAdjustments, lambdaG)
%estimateStage2 Fit the growth process and prepare the lambdaZ auxiliary regression.
setup = prepareStageData(data, options, usesCovidAdjustments, true);
numberOfPeriods = setup.numberOfPeriods;
isParameters = setup.isParameters;
phillipsParameters = setup.phillipsParameters;
observations = setup.observations;
regressors = [setup.outputLags, setup.realRateLags, setup.inflationLags, ...
    setup.priceInflation, ones(numberOfPeriods, 1)];

% Stage-specific parameter order and constraints.
initialParameters = [isParameters(1:4)', -isParameters(3), phillipsParameters(1:2)', ...
    phillipsParameters(4:6)', setup.isStandardDeviation, setup.phillipsStandardDeviation, 0.5];
phiIndex = [];
if usesCovidAdjustments
    regressors = [regressors, setup.covidLags];
    initialParameters = [initialParameters, isParameters(end)];
    phiIndex = 14;
end
[initialParameters, lowerBounds, upperBounds, kappaSchedule] = parameterBounds( ...
    initialParameters, options, usesCovidAdjustments, 2, numberOfPeriods, phiIndex);

% Fit the stage-specific state representation.
if usesCovidAdjustments
    potentialTrend = hpfilter(setup.logOutput(5:end), Smoothing=36000);
    potentialGrowth = diff(potentialTrend);
    initialState = [100 * potentialTrend(4:-1:2); 100 * potentialGrowth(3:-1:1)];
    [parameters, logLikelihood, filteredStates, smoothedStates, initialCovariance, optimization] = ...
        rstar.utils.fitStateSpace(observations, initialParameters, lowerBounds, upperBounds, ...
        0.2 * eye(numel(initialState)), @(parameters, covariance) stage2Map( ...
        parameters, observations, regressors, lambdaG, initialState, covariance, kappaSchedule, true), ...
        OptimizationOptions=options.OptimizationOptions);
else
    [parameters, logLikelihood, filteredStates, smoothedStates, initialState, initialCovariance, optimization] = ...
        fitOriginalLW(observations, initialParameters, lowerBounds, upperBounds, ...
        @(parameters) stage2Map(parameters, observations, regressors, lambdaG, [], [], kappaSchedule, false), ...
        struct("Stage", 2, "OptimizationOptions", options.OptimizationOptions));
end

% The legacy smoothed series retain the two reconstructed lag periods.
covidPhi = phi(parameters, phiIndex);
potentialSmoothed = [smoothedStates(1, [3, 2])'; smoothedStates(:, 1)];
outputGapSmoothed = 100 * setup.logOutput(7:end) - potentialSmoothed - ...
    covidPhi * setup.covidDummy(7:end);
results = struct("theta", parameters(:), "logLikelihood", logLikelihood, ...
    "filteredStates", filteredStates, "smoothedStates", smoothedStates, ...
    "trendFiltered", 4 * filteredStates(:, 4), "trendSmoothed", 4 * smoothedStates(:, 4), ...
    "potentialFiltered", filteredStates(:, 1) / 100, "potentialSmoothed", potentialSmoothed, ...
    "outputGapFiltered", observations(:, 1) - filteredStates(:, 1) - covidPhi * setup.covidLags(:, 1), ...
    "outputGapSmoothed", outputGapSmoothed, "y", outputGapSmoothed(3:end), ...
    "x", [outputGapSmoothed(2:end-1), outputGapSmoothed(1:end-2), ...
    mean(regressors(:, 3:4), 2), 4 * smoothedStates(:, 4), ones(numberOfPeriods, 1)], ...
    "kappa", rstar.utils.kappaValues(parameters, kappaSchedule), ...
    "kappaSchedule", kappaSchedule, "initialState", initialState, ...
    "initialCovariance", initialCovariance, "initialParameters", initialParameters(:), ...
    "optimization", optimization);
end

function results = estimateStage3(data, options, usesCovidAdjustments, lambdaG, lambdaZ)
%estimateStage3 Fit r-star and its time-varying z component.
setup = prepareStageData(data, options, usesCovidAdjustments, true);
isParameters = setup.isParameters;
phillipsParameters = setup.phillipsParameters;
observations = setup.observations;
regressors = [setup.outputLags, setup.realRateLags, setup.inflationLags, setup.priceInflation];

% Stage-specific parameter order and constraints.
initialParameters = [isParameters(1:3)', phillipsParameters(1:2)', ...
    phillipsParameters(4:6)', 1, setup.isStandardDeviation, setup.phillipsStandardDeviation, 0.7];
phiIndex = [];
if usesCovidAdjustments
    regressors = [regressors, setup.covidLags];
    initialParameters = [initialParameters, isParameters(end)];
    phiIndex = 13;
end
[initialParameters, lowerBounds, upperBounds, kappaSchedule] = parameterBounds( ...
    initialParameters, options, usesCovidAdjustments, 3, setup.numberOfPeriods, phiIndex);

% Stage-specific initialization: HP for LW2023, deterministic trend for original LW.
if usesCovidAdjustments
    potentialTrend = hpfilter(setup.logOutput(5:end), Smoothing=36000);
    potentialGrowth = diff(potentialTrend);
    initialState = [100 * potentialTrend(4:-1:2); 100 * potentialGrowth(3:-1:1); zeros(3, 1)];
else
    initialState = [100 * setup.deterministicTrend(5:-1:3); ...
        100 * setup.deterministicCoefficients(2); 100 * setup.deterministicCoefficients(2); 0; 0];
end

% Fit the stage-specific state representation.
if usesCovidAdjustments
    [parameters, logLikelihood, filteredStates, smoothedStates, initialCovariance, optimization] = ...
        rstar.utils.fitStateSpace(observations, initialParameters, lowerBounds, upperBounds, ...
        0.2 * eye(numel(initialState)), @(parameters, covariance) stage3Map( ...
        parameters, observations, regressors, lambdaG, lambdaZ, initialState, ...
        covariance, kappaSchedule, true, false), OptimizationOptions=options.OptimizationOptions);
else
    [parameters, logLikelihood, filteredStates, smoothedStates, initialState, initialCovariance, optimization] = ...
        fitOriginalLW(observations, initialParameters, lowerBounds, upperBounds, ...
        @(parameters, covariance, initialize) stage3Map(parameters, observations, regressors, ...
        lambdaG, lambdaZ, initialState, covariance, kappaSchedule, false, initialize), ...
        struct("Stage", 3, "OptimizationOptions", options.OptimizationOptions));
end

% Preserve the public natural-rate, growth, potential-output, and gap series.
zStateIndex = 6 + usesCovidAdjustments;
trendFiltered = 4 * filteredStates(:, 4);
trendSmoothed = 4 * smoothedStates(:, 4);
covidPhi = phi(parameters, phiIndex);
results = struct("theta", parameters(:), "logLikelihood", logLikelihood, ...
    "filteredStates", filteredStates, "smoothedStates", smoothedStates, ...
    "trendFiltered", trendFiltered, "trendSmoothed", trendSmoothed, ...
    "zFiltered", filteredStates(:, zStateIndex), "zSmoothed", smoothedStates(:, zStateIndex), ...
    "rstarFiltered", parameters(9) * trendFiltered + filteredStates(:, zStateIndex), ...
    "rstarSmoothed", parameters(9) * trendSmoothed + smoothedStates(:, zStateIndex), ...
    "potentialFiltered", filteredStates(:, 1) / 100, "potentialSmoothed", smoothedStates(:, 1) / 100, ...
    "outputGapFiltered", observations(:, 1) - filteredStates(:, 1) - covidPhi * setup.covidLags(:, 1), ...
    "outputGapSmoothed", observations(:, 1) - smoothedStates(:, 1) - covidPhi * setup.covidLags(:, 1), ...
    "kappaSchedule", kappaSchedule, "initialState", initialState, ...
    "initialCovariance", initialCovariance, "initialParameters", initialParameters(:), ...
    "optimization", optimization);
end

function setup = prepareStageData(data, options, usesCovidAdjustments, includeRealRate)
%prepareStageData Share LW data extraction, lag matrices, and starting regressions.
logOutput = data.("gdp.log");
inflation = data.inflation;
oilInflation = data.("oil.price.inflation") - inflation;
importInflation = data.("import.price.inflation") - inflation;
realRate = data.interest - data.("inflation.expectations");
covidDummy = zeros(size(logOutput));
if usesCovidAdjustments
    covidDummy = data.("covid.ind");
end
numberOfPeriods = numel(logOutput) - 8;
[deterministicTrend, deterministicCoefficients] = rstar.internal.lwInitialTrend(logOutput, data);
initialOutputGap = 100 * (logOutput(5:end) - deterministicTrend);
realRateLags = [realRate(8:end-1), realRate(7:end-2)];

% Keep the original IS residual arithmetic and the reference COVID starting fit.
if usesCovidAdjustments
    initializationRate = [];
    if includeRealRate
        initializationRate = realRate;
    end
    [isParameters, isResiduals] = rstar.internal.initialCovidIS( ...
        initialOutputGap, initializationRate, covidDummy, options, 8);
else
    response = initialOutputGap(5:end);
    gapLag1 = initialOutputGap(4:end-1);
    gapLag2 = initialOutputGap(3:end-2);
    isRegressors = [gapLag1, gapLag2];
    if includeRealRate
        averageRate = mean(realRateLags, 2);
        isRegressors = [isRegressors, averageRate, ones(numel(response), 1)];
    end
    isParameters = rstar.utils.ols(isRegressors, response);
    isResiduals = response - isParameters(1) * gapLag1 - isParameters(2) * gapLag2;
    if includeRealRate
        isResiduals = isResiduals - isParameters(3) * averageRate - isParameters(4);
    end
end

inflationLags = [inflation(8:end-1), ...
    mean([inflation(7:end-2), inflation(6:end-3), inflation(5:end-4)], 2), ...
    mean([inflation(4:end-5), inflation(3:end-6), inflation(2:end-7), inflation(1:end-8)], 2)];
priceInflation = [oilInflation(8:end-1), importInflation(9:end)];
phillipsRegressors = [inflationLags, ...
    initialOutputGap(4:end-1) - isParameters(end) * covidDummy(8:end-1), priceInflation];
[phillipsParameters, ~, phillipsStandardDeviation] = ...
    rstar.utils.ols(phillipsRegressors, inflation(9:end));
isStandardDeviation = sqrt(sum(isResiduals.^2) / (numberOfPeriods - numel(isParameters)));

setup = struct("numberOfPeriods", numberOfPeriods, "logOutput", logOutput, ...
    "covidDummy", covidDummy, "observations", [100 * logOutput(9:end), inflation(9:end)], ...
    "outputLags", [100 * logOutput(8:end-1), 100 * logOutput(7:end-2)], ...
    "realRateLags", realRateLags, "inflationLags", inflationLags, "priceInflation", priceInflation, ...
    "covidLags", [covidDummy(9:end), covidDummy(8:end-1), covidDummy(7:end-2)], ...
    "deterministicTrend", deterministicTrend, "deterministicCoefficients", deterministicCoefficients, ...
    "isParameters", isParameters, "phillipsParameters", phillipsParameters, ...
    "isStandardDeviation", isStandardDeviation, "phillipsStandardDeviation", phillipsStandardDeviation);
end

function [initialParameters, lowerBounds, upperBounds, kappaSchedule] = ...
        parameterBounds(initialParameters, options, usesCovidAdjustments, ...
        stageNumber, numberOfPeriods, phiIndex)
lowerBounds = -inf(size(initialParameters));
upperBounds = inf(size(initialParameters));
if stageNumber == 1
    phillipsSlopeIndex = 5;
    scaleIndices = 9:11;
else
    phillipsSlopeIndex = 8 - 2 * (stageNumber == 3);
    scaleIndices = (numel(initialParameters)-2-usesCovidAdjustments): ...
        numel(initialParameters)-usesCovidAdjustments;
end
% The original LW driver constrains Phillips slopes only in stages 2 and 3.
if usesCovidAdjustments || stageNumber > 1
    lowerBounds(phillipsSlopeIndex) = options.PhillipsCurveLowerBound;
    initialParameters(phillipsSlopeIndex) = max(initialParameters(phillipsSlopeIndex), ...
        lowerBounds(phillipsSlopeIndex));
end
if stageNumber > 1
    upperBounds(3) = options.ISCurveUpperBound;
    initialParameters(3) = min(initialParameters(3), upperBounds(3));
end
lowerBounds(scaleIndices) = 0;
kappaSchedule = zeros(numberOfPeriods, 1);
if ~usesCovidAdjustments
    return
end
if ~options.EstimatePhi
    lowerBounds(phiIndex) = options.FixedPhi;
    upperBounds(phiIndex) = options.FixedPhi;
    initialParameters(phiIndex) = options.FixedPhi;
end
if ~options.UseKappa
    return
end
[initialParameters, lowerBounds, upperBounds, kappaSchedule] = rstar.utils.appendKappaParameters( ...
    initialParameters, lowerBounds, upperBounds, numberOfPeriods, ...
    KappaInputs=options.KappaInputs, SampleStart=options.SampleStart, ...
    UseKappa=options.UseKappa);
end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = ...
        stage1Map(parameters, observations, regressors, initialState, ...
        initialCovariance, kappaSchedule, usesCovidAdjustments)
%stage1Map Map stage-1 parameters to the LW state-space representation.
%
% States are [y*_t, y*_(t-1), y*_(t-2)].  The first observation is
% log output and the second is inflation.

outputLag1 = parameters(1);
outputLag2 = parameters(2);
phillipsSlope = parameters(5);
outputGapStd = parameters(9);
inflationStd = parameters(10);
potentialOutputStd = parameters(11);

A = [1, 0, 0; 1, 0, 0; 0, 1, 0];
B = diag([potentialOutputStd, 0, 0]);
C = [1, -outputLag1, -outputLag2; 0, -phillipsSlope, 0];
D = rstar.utils.observationNoise(parameters, outputGapStd, inflationStd, ...
    kappaSchedule);

regressionCoefficients = [ ...
    outputLag1, phillipsSlope
    outputLag2, 0
    0, parameters(3)
    0, parameters(4)
    0, 1 - parameters(3) - parameters(4)
    0, parameters(6)
    0, parameters(7)];
if usesCovidAdjustments
    phi = parameters(12);
    regressionCoefficients = [regressionCoefficients
        phi, 0
        -outputLag1 * phi, -phillipsSlope * phi
        -outputLag2 * phi, 0];
end

if usesCovidAdjustments
    timeIndex = (1:size(observations, 1))';
    observations(:, 1) = observations(:, 1) - timeIndex * parameters(8);
    regressors(:, 1) = regressors(:, 1) - (timeIndex - 1) * parameters(8);
    regressors(:, 2) = regressors(:, 2) - (timeIndex - 2) * parameters(8);
    % At time zero the lag states have trends -g and -2g. Removing those
    % trends makes this representation equivalent to the R level/drift model.
    Mean0 = initialState + [0; parameters(8); 2 * parameters(8)];
    Cov0 = initialCovariance;
    StateType = [2, 2, 2];
    DeflateY = observations - regressors * regressionCoefficients;
else
    DeflateY = observations - regressors * regressionCoefficients;
    drift = [parameters(8); 0; 0];
    [Mean0, Cov0] = originalLWInitialization(A, B, C, D, DeflateY, ...
        struct("Stage", 1,"Drift", drift));
    % A fixed constant state represents the reference's drift in actual levels.
    A = [A, drift; zeros(1, 3), 1];
    B = [B; zeros(1, size(B, 2))];
    C = [C, zeros(2, 1)];
    Mean0 = [Mean0; 1];
    Cov0 = blkdiag(Cov0, 0);
    StateType = [2, 2, 2, 1];
end
end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = ...
        stage2Map(parameters, observations, regressors, lambdaG, initialState, ...
        initialCovariance, kappaSchedule, usesCovidAdjustments)
%stage2Map Map stage-2 parameters to the LW state-space representation.
%
% The 2023 specification retains current growth and two growth lags; the
% original specification has one growth state.

outputLag1 = parameters(1);
outputLag2 = parameters(2);
interestRateSlope = parameters(3);
phillipsSlope = parameters(8);
outputGapStd = parameters(11);
inflationStd = parameters(12);
potentialOutputStd = parameters(13);

if usesCovidAdjustments
    A = [1, 0, 0, 1, 0, 0; 1, 0, 0, 0, 0, 0; 0, 1, 0, 0, 0, 0; ...
         0, 0, 0, 1, 0, 0; 0, 0, 0, 1, 0, 0; 0, 0, 0, 0, 1, 0];
else
    A = [1, 0, 0, 1; 1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 0, 1];
end

B = diag([potentialOutputStd, zeros(1, size(A, 1)-1)]);
B(4, 4) = lambdaG * potentialOutputStd;
C = rstar.internal.lwStage2ObservationMatrix(parameters, usesCovidAdjustments);
D = rstar.utils.observationNoise(parameters, outputGapStd, inflationStd, ...
    kappaSchedule);

regressionCoefficients = [ ...
    outputLag1, phillipsSlope
    outputLag2, 0
    interestRateSlope/2, 0
    interestRateSlope/2, 0
    0, parameters(6)
    0, parameters(7)
    0, 1 - parameters(6) - parameters(7)
    0, parameters(9)
    0, parameters(10)
    parameters(4), 0];
if usesCovidAdjustments
    phi = parameters(14);
    regressionCoefficients = [regressionCoefficients
        phi, 0
        -outputLag1 * phi, -phillipsSlope * phi
        -outputLag2 * phi, 0];
end

StateType = [0, 0, 0, repmat(2, 1, size(A, 1)-3)];
DeflateY = observations - regressors * regressionCoefficients;
if usesCovidAdjustments
    Mean0 = initialState;
    Cov0 = initialCovariance;
else
    [Mean0, Cov0] = originalLWInitialization(A, B, C, D, DeflateY, struct("Stage", 2));
end
end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = stage3Map( ...
        parameters, observations, regressors, lambdaG, lambdaZ, initialState, ...
        initialCovariance, kappaSchedule, usesCovidAdjustments, initializeOriginal)
%stage3Map Map stage-3 parameters to the LW state-space representation.

outputLag1 = parameters(1);
outputLag2 = parameters(2);
interestRateSlope = parameters(3);
phillipsSlope = parameters(6);
growthContribution = parameters(9);
outputGapStd = parameters(10);
inflationStd = parameters(11);
potentialOutputStd = parameters(12);

numberOfStates = 7 + 2 * usesCovidAdjustments;
A = zeros(numberOfStates);
A(1, [1, 4]) = 1;
A(2, 1) = 1;
A(3, 2) = 1;
A(4, 4) = 1;
A(5, 4) = 1;
A(6, 6) = 1;
A(7, 6) = 1;
if usesCovidAdjustments
    A = zeros(9);
    A(1, [1, 4]) = 1;
    A(2, 1) = 1;
    A(3, 2) = 1;
    A(4, 4) = 1;
    A(5, 4) = 1;
    A(6, 5) = 1;
    A(7, 7) = 1;
    A(8, 7) = 1;
    A(9, 8) = 1;
end

B = diag([potentialOutputStd, zeros(1, numberOfStates - 1)]);
B(4, 4) = lambdaG * potentialOutputStd;
if ~usesCovidAdjustments
    % Original LW shares the growth shock with potential output, so B*B' has Q(1, 4).
    B(1, 4) = B(4, 4);
end
zStateIndex = 6 + usesCovidAdjustments;
B(zStateIndex, zStateIndex) = lambdaZ * outputGapStd / interestRateSlope;

if usesCovidAdjustments
    C = [1, -outputLag1, -outputLag2, 0, ...
        -2 * growthContribution * interestRateSlope, ...
        -2 * growthContribution * interestRateSlope, 0, ...
        -interestRateSlope / 2, -interestRateSlope / 2
        0, -phillipsSlope, 0, 0, 0, 0, 0, 0, 0];
else
    C = [1, -outputLag1, -outputLag2, ...
        -2 * growthContribution * interestRateSlope, ...
        -2 * growthContribution * interestRateSlope, ...
        -interestRateSlope / 2, -interestRateSlope / 2
        0, -phillipsSlope, 0, 0, 0, 0, 0];
end
D = rstar.utils.observationNoise(parameters, outputGapStd, inflationStd, ...
    kappaSchedule);

regressionCoefficients = [ ...
    outputLag1, phillipsSlope
    outputLag2, 0
    interestRateSlope / 2, 0
    interestRateSlope / 2, 0
    0, parameters(4)
    0, parameters(5)
    0, 1 - parameters(4) - parameters(5)
    0, parameters(7)
    0, parameters(8)];
if usesCovidAdjustments
    covidPhi = parameters(13);
    regressionCoefficients = [regressionCoefficients
        covidPhi, 0
        -outputLag1 * covidPhi, -phillipsSlope * covidPhi
        -outputLag2 * covidPhi, 0];
end

StateType = [0, 0, 0, 2, 2, 0, 0, zeros(1, 2 * usesCovidAdjustments)];
DeflateY = observations - regressors * regressionCoefficients;
if ~usesCovidAdjustments && initializeOriginal
    [Mean0, Cov0] = originalLWInitialization(A, B, C, D, DeflateY, ...
        struct("Stage", 3,"FallbackMean", initialState,"FallbackCovariance", initialCovariance));
else
    Mean0 = initialState;
    Cov0 = initialCovariance;
end
end

function [parameters, logLikelihood, filteredStates, smoothedStates, initialState, ...
        initialCovariance, optimization] = ...
        fitOriginalLW(observations, initialParameters, lowerBounds, upperBounds, parameterMap, configuration)
% Original stages 1/2 initialize inside the likelihood; only stage 3 needs a preliminary fit.
numberOfPhysicalStates = [3, 4, 7];
numberOfPhysicalStates = numberOfPhysicalStates(configuration.Stage);
fallbackCovariance = [];
optimization = struct;
if configuration.Stage == 3
    model = ssm(@(candidate) parameterMap(candidate, .2*eye(numberOfPhysicalStates), false));
    [preliminaryModel, preliminaryParameters, ~, preliminaryOutput] = rstar.internal.fitParameters( ...
        model, observations, initialParameters, lowerBounds, upperBounds, configuration.OptimizationOptions);
    [~, ~, firstForecast] = filter(preliminaryModel, observations(1, :));
    fallbackCovariance = firstForecast.ForecastedStatesCov;
    optimization.preliminary = preliminaryOutput;
    optimization.preliminaryParameters = preliminaryParameters;
    model = ssm(@(candidate) parameterMap(candidate, fallbackCovariance, true));
else
    model = ssm(parameterMap);
end
[~, parameters, logLikelihood, finalOutput] = rstar.internal.fitParameters( ...
    model, observations, initialParameters, lowerBounds, upperBounds, configuration.OptimizationOptions);
filteredStates = filter(model, observations, Params=parameters);
smoothedStates = smooth(model, observations, Params=parameters);
[A, B, C, D, ~, ~, ~, deflatedObservations] = model.ParamMap(parameters);
diagnosticConfiguration = struct("Stage", configuration.Stage);
if configuration.Stage == 1
    diagnosticConfiguration.Drift = A(1:numberOfPhysicalStates, end);
    A = A(1:numberOfPhysicalStates, 1:numberOfPhysicalStates);
    B = B(1:numberOfPhysicalStates, :);
    C = C(:, 1:numberOfPhysicalStates);
elseif configuration.Stage == 3
    diagnosticConfiguration.FallbackMean = preliminaryModel.Mean0;
    diagnosticConfiguration.FallbackCovariance = fallbackCovariance;
end
[initialState, initialCovariance, initialization] = originalLWInitialization( ...
    A, B, C, D, deflatedObservations, diagnosticConfiguration);
filteredStates = filteredStates(:, 1:numberOfPhysicalStates);
smoothedStates = smoothedStates(:, 1:numberOfPhysicalStates);
initialState = initialState(1:numberOfPhysicalStates);
initialCovariance = initialCovariance(1:numberOfPhysicalStates, 1:numberOfPhysicalStates);
optimization.final = finalOutput;
optimization.initialization = initialization;
end

function [initialState, initialCovariance, method] = ...
        originalLWInitialization(A, B, C, D, deflatedObservations, configuration)
% Match the original R GLS design, period ordering and unweighted covariance scale.
numberOfStates = size(A, 1);
numberOfSeries = size(C, 1);
numberOfObservations = 5;
if configuration.Stage == 1
    numberOfObservations = 4;
end
if iscell(D)
    measurementFactor = D{1};
else
    measurementFactor = D;
end
Q = B*B';
R = measurementFactor*measurementFactor';
powers = zeros(numberOfStates, numberOfStates, numberOfObservations);
powers(:, :, 1) = eye(numberOfStates);
for index = 2:numberOfObservations
    powers(:, :, index) = powers(:, :, index-1)*A;
end
design = zeros(numberOfSeries*numberOfObservations, numberOfStates);
omega = zeros(numberOfSeries*numberOfObservations);
response = reshape(deflatedObservations(1:numberOfObservations, :)', [], 1);
drift = zeros(numberOfStates, 1);
if isfield(configuration,"Drift")
    drift = configuration.Drift;
end
offset = zeros(numberOfStates, 1);
for period = 0:numberOfObservations-1
    rows = period*numberOfSeries+(1:numberOfSeries);
    design(rows, :) = C*powers(:, :, period+1);
    response(rows) = response(rows)-C*offset;
    offset = A*offset+drift;
    for other = 0:period
        columns = other*numberOfSeries+(1:numberOfSeries);
        block = zeros(numberOfSeries);
        for shock = 1:other
            block = block+C*powers(:, :, period-shock+1)*Q*powers(:, :, other-shock+1)'*C';
        end
        if period == other
            block = block+R;
        end
        omega(rows, columns) = block;
        omega(columns, rows) = block';
    end
end
% The seven-state original model has an unobservable GLS design. The rank guard
% ensures roundoff cannot enter the reference's dimensionally invalid GLS branch.
if configuration.Stage == 3 && (rank(design) < numberOfStates || det(omega) <= 1e-16)
    initialState = configuration.FallbackMean;
    initialCovariance = configuration.FallbackCovariance;
    method = "trend-fallback";
    return
end
information = design'*(omega\design);
if configuration.Stage == 3 && det(information) <= 1e-16
    initialState = configuration.FallbackMean;
    initialCovariance = configuration.FallbackCovariance;
    method = "trend-fallback";
    return
end
initialState = information\(design'*(omega\response));
residuals = response-design*initialState;
denominator = numberOfSeries*numberOfObservations-numberOfStates;
if configuration.Stage == 1
    denominator = 3; % Literal denominator in the original replication code.
end
initialCovariance = information\(eye(numberOfStates)*sum(residuals.^2)/denominator);
initialCovariance = (initialCovariance+initialCovariance')/2;
method = "gls";
end

function value = phi(parameters, index)
value = 0;
if ~isempty(index)
    value = parameters(index);
end
end
