function [lambda, exponentialWald, lambdaIndex] = expwaldstat(response, predictors, options)
%expwaldstat Estimate a signal-to-noise ratio from an exponential-Wald statistic.
%
%   lambda = rstar.utils.expwaldstat(response, predictors) computes the
%   Stock-Watson (1998) exponential-Wald statistic over all admissible
%   break dates and maps it to its median-unbiased signal-to-noise estimate.
%
%   lambda = rstar.utils.expwaldstat(..., Weights=weights) uses weighted
%   least squares. Scale controls the denominator used to convert the
%   table index to lambda and defaults to the number of observations.
%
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

statistics = zeros(numberOfPeriods - 7, 1);
rootWeights = sqrt(options.Weights);
weightedResponse = rootWeights .* response;
numberOfCoefficients = size(predictors,2) + 1;
degreesOfFreedom = sum(options.Weights) - numberOfCoefficients;
if degreesOfFreedom <= 0 || numberOfPeriods <= numberOfCoefficients
    error("rstar:utils:expwaldstat:InsufficientDegreesOfFreedom", ...
        "The reference variance denominator sum(Weights)-p must be positive and n must exceed p.");
end
zeroResidualThreshold = eps(max(1,norm(weightedResponse)))*numberOfPeriods;
timeIndex = (1:numberOfPeriods)';
for breakIndex = 4:(numberOfPeriods - 4)
    breakRegressor = double(timeIndex > breakIndex);
    design = [predictors, breakRegressor];
    weightedDesign = rootWeights .* design;
    [orthogonal, triangular] = qr(weightedDesign,0);
    if rank(triangular) < size(design,2)
        error("rstar:utils:expwaldstat:RankDeficient", ...
            "The predictors and break indicator must have full column rank at every tested break.");
    end
    coefficients = triangular \ (orthogonal' * weightedResponse);
    residuals = response - design * coefficients;
    residualVariance = sum(options.Weights .* residuals.^2) / ...
        degreesOfFreedom;
    if norm(rootWeights .* residuals) <= zeroResidualThreshold
        error("rstar:utils:expwaldstat:ZeroResidualVariance", ...
            "A break regression has zero residual variance; its Wald statistic is undefined.");
    end
    % Only the last diagonal element of (X'WX)^-1 is needed.
    varianceDirection = triangular' \ [zeros(size(design,2)-1,1);1];
    statistics(breakIndex - 3) = coefficients(end) / ...
        sqrt(residualVariance * sum(varianceDirection.^2));
end

logTerms = statistics.^2 / 2;
maximumLogTerm = max(logTerms);
exponentialWald = maximumLogTerm + log(mean(exp(logTerms-maximumLogTerm)));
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
