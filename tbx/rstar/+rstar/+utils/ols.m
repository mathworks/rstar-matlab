function [coefficients, residuals, standardDeviation] = ols(design, response)
%ols Fit an ordinary least-squares regression.
%
%   [coefficients, residuals, standardDeviation] = rstar.utils.ols(design,
%   response) regresses the column vector response on the columns of
%   design. standardDeviation is the residual standard deviation.
%
%   Copyright 2026 The MathWorks, Inc.

arguments
    design {mustBeNumeric, mustBeReal, mustBeFinite, mustBeMatrix, mustBeNonempty}
    response {mustBeNumeric, mustBeReal, mustBeFinite, mustBeMatrix, mustBeNonempty}
end

if size(design,1) ~= size(response,1)
    error("rstar:utils:ols:IncompatibleSize", ...
        "Design and response must have the same number of rows.");
end
if size(response,2) ~= 1
    error("rstar:utils:ols:InvalidResponse", ...
        "Response must be a column vector.");
end
if size(design,1) <= size(design,2)
    error("rstar:utils:ols:InsufficientDegreesOfFreedom", ...
        "The regression needs more observations than coefficients.");
end
if rank(design) < size(design,2)
    error("rstar:utils:ols:RankDeficient", "The regression design must have full column rank.");
end

coefficients = design \ response;
if nargout > 1
    residuals = response - design * coefficients;
end
if nargout > 2
    standardDeviation = sqrt(sum(residuals.^2) / ...
        (size(design,1) - size(design,2)));
    if norm(residuals) <= eps(max(1,norm(response)))*size(design,1)
        error("rstar:utils:ols:ZeroResidualVariance", ...
            "Residual variance is numerically zero; a positive starting scale cannot be estimated.");
    end
end
end
