function factor = hlwStage3InnovationFactor(lambdaG,lambdaZ,sigmaPotential,sigmaGap,rateSlope)
%hlwStage3InnovationFactor Factor the original HLW covariance, including zero-scale limits.
% Kept independently testable because the optimizer can visit sigmaPotential=0.
% Copyright 2026 The MathWorks, Inc.
arguments
    lambdaG (1,1) double {mustBeFinite,mustBeReal,mustBeNonnegative}
    lambdaZ (1,1) double {mustBeFinite,mustBeReal,mustBeNonnegative}
    sigmaPotential (1,1) double {mustBeFinite,mustBeReal,mustBeNonnegative}
    sigmaGap (1,1) double {mustBeFinite,mustBeReal,mustBeNonnegative}
    rateSlope (1,1) double {mustBeFinite,mustBeReal,mustBeNegative}
end
factor = zeros(7);
normalizer = sqrt(1+lambdaG^2);
factor(1,1) = normalizer*sigmaPotential;
factor(4,1) = sigmaPotential*lambdaG^2/normalizer;
factor(4,4) = sigmaPotential*lambdaG/normalizer;
factor(6,6) = lambdaZ*sigmaGap/rateSlope;
end
