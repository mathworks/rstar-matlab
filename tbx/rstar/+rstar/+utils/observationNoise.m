function noise = observationNoise(parameters, outputGapStandardDeviation, ...
        inflationStandardDeviation, kappaSchedule)
%observationNoise Construct period-specific measurement-noise factors.
%
%   Copyright 2026 The MathWorks, Inc.

arguments
    parameters {mustBeNumeric, mustBeFinite, mustBeReal}
    outputGapStandardDeviation (1,1) double {mustBeFinite, mustBeReal}
    inflationStandardDeviation (1,1) double {mustBeFinite, mustBeReal}
    kappaSchedule (:,1) double {mustBeInteger, mustBeReal, mustBeNonnegative}
end

kappa = rstar.utils.kappaValues(parameters, kappaSchedule);
noise = cell(numel(kappaSchedule), 1);
base = diag([outputGapStandardDeviation, inflationStandardDeviation]);
for value = unique(kappa)'
    selected = kappa == value;
    noise(selected) = repmat({value*base},sum(selected),1);
end
end
