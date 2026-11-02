function options = maximumLikelihoodOptions(nvArgs)
%maximumLikelihoodOptions Return settings for state-space estimation.
%
%   options = rstar.utils.maximumLikelihoodOptions creates fmincon
%   settings used by the r-star estimators. Specify name-value arguments
%   from optim.options.Fmincon to override the project defaults.
%
%   Copyright 2026 The MathWorks, Inc.

arguments
    nvArgs.?optim.options.Fmincon
end

overrides = namedargs2cell(nvArgs);
options = optimoptions(@fmincon, ...
    Algorithm = "interior-point", ...
    MaxIterations=5000, ...
    MaxFunctionEvaluations=5000, ...
    OptimalityTolerance=1e-8, ...
    UseParallel=false, ...
    ScaleProblem= true, ...
    Display="off");

options = optimoptions(options, overrides{:});
end
