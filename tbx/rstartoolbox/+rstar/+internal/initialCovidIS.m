function [parameters, residuals] = initialCovidIS(gap, realRate, indicator, options, presample)
%initialCovidIS Match the reference COVID IS starting fit and residual
%convention.
%
% Parameters are [a1;a2;phi] without a rate, or [a1;a2;ar;a0;phi] with one.
% The caller uses T-numel(parameters) for the reference scale, even when
% phi was inserted after fitting rather than estimated.

% Copyright 2026 The MathWorks, Inc.

arguments
    gap (:,1) double {mustBeFinite, mustBeReal}
    realRate (:,1) double {mustBeFinite, mustBeReal}
    indicator (:,1) double {mustBeFinite, mustBeReal}
    options (1,1) rstar.CovidAdjustedOptions
    presample (1,1) double {mustBeMember(presample, [4,8])}
end

response = gap(5:end);
lag1 = gap(4:end-1);
lag2 = gap(3:end-2);
d = indicator(presample+1:end);
d1 = indicator(presample:end-1);
d2 = indicator(presample-1:end-2);
includeRate = ~isempty(realRate);
design = [lag1, lag2];
if includeRate
    averageRate = (realRate(presample:end-1)+realRate(presample-1:end-2))/2;
    design = [design, averageRate, ones(numel(response),1)];
end

% Model workflows pass resolved bounds. NaT retains the dispatcher's
% historical default for an explicitly unbounded direct stage call.
estimateInitialPhi = options.EstimatePhi && ...
    (isnat(options.SampleEnd) || year(options.SampleEnd) >= 2020);
if estimateInitialPhi
    if includeRate
        objective = @(p) response-p(5)*d-p(1)*(lag1-p(5)*d1)- ...
            p(2)*(lag2-p(5)*d2)-p(3)*averageRate-p(4);
    else
        objective = @(p) response-p(3)*d-p(1)*(lag1-p(3)*d1)-p(2)*(lag2-p(3)*d2);
    end
    [parameters, ~, residuals] = lsqnonlin(objective, zeros(size(design,2)+1,1), [], [], ...
        optimoptions(@lsqnonlin, Display="off"));
else
    [coefficients, residuals] = rstar.utils.ols(design, response);
    % R uses predict(nls.is) BEFORE replacing the appended phi. Deliberately
    % do not recompute residuals with a nonzero fixed phi (a source caveat).
    phiValue = 0;
    if ~options.EstimatePhi
        phiValue = options.FixedPhi;
    end
    parameters = [coefficients; phiValue];
end
end
