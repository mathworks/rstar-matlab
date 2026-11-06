function factor = lwStage3InnovationFactor(potentialOutputStd, outputGapStd, ...
        interestRateSlope, lambdaG, lambdaZ, usesCovidAdjustments)
%lwStage3InnovationFactor Construct the LW stage-3 process-noise factor.

% Copyright 2026 The MathWorks, Inc.

arguments
    potentialOutputStd (1,1) double {mustBeFinite, mustBeNonnegative}
    outputGapStd (1,1) double {mustBeFinite, mustBeNonnegative}
    interestRateSlope (1,1) double {mustBeFinite, mustBeNonzero}
    lambdaG (1,1) double {mustBeFinite, mustBeNonnegative}
    lambdaZ (1,1) double {mustBeFinite, mustBeNonnegative}
    usesCovidAdjustments (1,1) logical
end

numberOfStates = 7 + 2*usesCovidAdjustments;
factor = diag([potentialOutputStd, zeros(1, numberOfStates - 1)]);
factor(4,4) = lambdaG * potentialOutputStd;
if ~usesCovidAdjustments
    factor(1,4) = factor(4,4);
end
zStateIndex = 6 + usesCovidAdjustments;
factor(zStateIndex,zStateIndex) = lambdaZ * outputGapStd / interestRateSlope;
end
