function [lambda, exponentialWald, lambdaIndex] = expwaldstat(response, predictors, options)
%expwaldstat Estimate a signal-to-noise ratio from an exponential-Wald statistic.
%
%   lambda = rstar.utils.expwaldstat(response, predictors) computes the
%   Stock-Watson (1998) exponential-Wald statistic for a mean shift over
%   all break dates 4..n-4 and maps it to its median-unbiased signal-to-noise
%   estimate. Predictors must include an intercept column, if needed.
%
%   lambda = rstar.utils.expwaldstat(..., Weights=weights) uses weighted
%   least squares. Scale controls the denominator used to convert the
%   table index to lambda and defaults to the number of observations.

%   Copyright 2026 The MathWorks, Inc.

arguments
    response (:,1) double {mustBeFinite, mustBeReal}
    predictors (:,:) double {mustBeFinite, mustBeReal}
    options.Weights (:,1) double {mustBeFinite, mustBeReal, mustBePositive} = ...
        ones(size(response))
    options.Scale (1,1) double {mustBeFinite, mustBeReal, mustBePositive} = ...
        numel(response)
end

numberOfPeriods = numel(response);
if size(predictors, 1) ~= numberOfPeriods || numel(options.Weights) ~= numberOfPeriods
    error("rstar:utils:expwaldstat:DimensionMismatch", ...
        "response, predictors, and Weights must have the same row count.");
end
if numberOfPeriods < 8
    error("rstar:utils:expwaldstat:InsufficientObservations", ...
        "At least eight observations are required for the break-date grid.");
end

rootWeights = sqrt(options.Weights);
weightedResponse = rootWeights .* response;
weightedPredictors = rootWeights .* predictors;
numberOfPredictors = size(predictors,2);
numberOfCoefficients = numberOfPredictors + 1;
degreesOfFreedom = sum(options.Weights) - numberOfCoefficients;
if degreesOfFreedom <= 0 || numberOfPeriods <= numberOfCoefficients
    error("rstar:utils:expwaldstat:InsufficientDegreesOfFreedom", ...
        "The reference variance denominator sum(Weights)-p must be positive and n must exceed p.");
end

[orthogonal, triangular] = qr(weightedPredictors, 0);
if rank(triangular) < numberOfPredictors
    error("rstar:utils:expwaldstat:RankDeficient", ...
        "The predictors and break indicator must have full column rank at every tested break.");
end

zeroResidualThreshold = eps(max(1,norm(weightedResponse)))*numberOfPeriods;
timeIndex = (1:numberOfPeriods)';
breakRegressors = double(timeIndex > (4:numberOfPeriods-4));
weightedBreaks = rootWeights .* breakRegressors;
residualResponse = weightedResponse - orthogonal*(orthogonal' * weightedResponse);
residualBreaks = weightedBreaks - orthogonal*(orthogonal' * weightedBreaks);
breakSumSquares = sum(residualBreaks.^2, 1);
rawBreakSumSquares = sum(weightedBreaks.^2, 1);
if any(breakSumSquares <= numberOfPeriods * eps * rawBreakSumSquares)
    error("rstar:utils:expwaldstat:RankDeficient", ...
        "The predictors and break indicator must have full column rank at every tested break.");
end

% Frisch-Waugh-Lovell reduces each break regression to one residualized dummy.
breakCoefficients = (residualBreaks' * residualResponse) ./ breakSumSquares';
weightedResiduals = residualResponse - residualBreaks .* breakCoefficients';
residualSumSquares = sum(weightedResiduals.^2, 1);
if any(sqrt(residualSumSquares) <= zeroResidualThreshold)
    error("rstar:utils:expwaldstat:ZeroResidualVariance", ...
        "A break regression has zero residual variance; its Wald statistic is undefined.");
end
statistics = breakCoefficients ./ sqrt((residualSumSquares' / degreesOfFreedom) ./ ...
    breakSumSquares');

logTerms = statistics.^2 / 2;
maximumLogTerm = max(logTerms);
exponentialWald = maximumLogTerm + log(mean(exp(logTerms - maximumLogTerm)));
criticalValues = [0.426, 0.476, 0.516, 0.661, 0.826, 1.111, ...
    1.419, 1.762, 2.355, 2.91, 3.413, 3.868, 4.925, 5.684, ...
    6.670, 7.690, 8.477, 9.191, 10.693, 12.024, 13.089, ...
    14.440, 16.191, 17.332, 18.699, 20.464, 21.667, 23.851, ...
    25.538, 26.762, 27.874];

if exponentialWald <= criticalValues(1)
    lambdaIndex = 0;
else
    interval = find(exponentialWald > criticalValues(1:end-1) & ...
        exponentialWald <= criticalValues(2:end), 1);
    if isempty(interval)
        error("rstar:utils:expwaldstat:OutOfRange", ...
            "The exponential-Wald statistic is outside the published table.");
    end
    lambdaIndex = interval - 1 + ...
        (exponentialWald - criticalValues(interval)) / ...
        (criticalValues(interval + 1) - criticalValues(interval));
end

lambda = lambdaIndex / options.Scale;
end
