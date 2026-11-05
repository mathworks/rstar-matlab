function [estimatedModel, parameters, logLikelihood, output] = ...
        fitParameters(model, observations, seed, lowerBounds, upperBounds, options)
%fitParameters Fit an ssm, preserve user callbacks, and reject unsuccessful
%termination.

% Copyright 2026 The MathWorks, Inc.

arguments
    model (1,1) ssm
    observations (:,:) double {mustBeFinite,mustBeReal}
    seed {mustBeNumeric,mustBeFinite,mustBeReal,mustBeVector}
    lowerBounds {mustBeNumeric,mustBeReal,mustBeVector}
    upperBounds {mustBeNumeric,mustBeReal,mustBeVector}
    options (1,1) optim.options.Fmincon
end
[estimatedModel,parameters,~,logLikelihood,output] = estimate(model,observations,seed, ...
    Options=options,lb=lowerBounds,ub=upperBounds,Display="off");
output.Options = options;
output.Successful = isscalar(output.ExitFlag) && output.ExitFlag>0;
output.Termination = "successful-solver-termination";
if ~output.Successful
    error("rstar:estimation:UnsuccessfulOptimization", ...
        "State-space estimation stopped unsuccessfully (exit flag %g). " + ...
        "Check identifiability, bounds, starting values and the optimization budget.",output.ExitFlag);
end
if ~isfinite(logLikelihood) || any(~isfinite(parameters))
    error("rstar:estimation:NonfiniteFit", "The fitted parameters and likelihood must be finite.");
end
end
