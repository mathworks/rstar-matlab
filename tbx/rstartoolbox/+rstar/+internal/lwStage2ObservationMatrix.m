function C = lwStage2ObservationMatrix(parameters, usesCovidAdjustments)
%lwStage2ObservationMatrix Construct the LW stage-2 state observation loadings.
%   Internal to the LW estimators. Original LW has one growth state; LW2023
%   has current growth and two growth lags.
%
%   Copyright 2026 The MathWorks, Inc.

if usesCovidAdjustments
    C = [1, -parameters(1), -parameters(2), 0, parameters(5)/2, parameters(5)/2
         0, -parameters(8), 0, 0, 0, 0];
else
    % Original LW loads the full growth coefficient onto its single growth state.
    C = [1, -parameters(1), -parameters(2), parameters(5)
         0, -parameters(8), 0, 0];
end
end
