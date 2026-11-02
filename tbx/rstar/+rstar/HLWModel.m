classdef HLWModel < rstar.Model
    %HLWModel Original Holston-Laubach-Williams specification.
    %
    %   Copyright 2026 The MathWorks, Inc.
    methods
        function obj = HLWModel(options)
            obj@rstar.Model(options);
            obj.Name = "HLW";
        end
    end

    methods (Access = protected)
        function validateData(obj, data)
            requiredVariables = ["gdp.log", "inflation", ...
                "inflation.expectations", "interest"];
            obj.validateRequiredVariables(data, requiredVariables);
        end

        function stage = estimateStage1(obj, data)
            logOutput = data.("gdp.log");
            inflation = data.inflation;

            stage = stage1(logOutput, inflation, obj.Options);
        end

        function stage = estimateStage2(obj, data, lambdaG)
            logOutput = data.("gdp.log");
            inflation = data.inflation;
            realRate = data.interest - data.("inflation.expectations");

            stage = stage2(logOutput, inflation, realRate, lambdaG, obj.Options);
        end

        function stage = estimateStage3(obj, data, lambdaG, lambdaZ)
            logOutput = data.("gdp.log");
            inflation = data.inflation;
            realRate = data.interest - data.("inflation.expectations");

            stage = stage3(logOutput, inflation, realRate, lambdaG, lambdaZ, ...
                obj.Options);
        end
    end
end

% HLW-only numerical implementation
function results = stage1(logOutput, inflation, options)

setup = prepareStageData(logOutput, inflation, []);
T = setup.numberOfPeriods;
xi_00 = setup.initialPotential;
b_is = setup.isParameters;
b_ph = setup.phillipsParameters;
y_data = setup.observations;
x_data = [setup.outputLags, setup.inflationLags];

theta0 = [b_is', b_ph(1), b_ph(3), 0.85, ...
    setup.isStandardDeviation, setup.phillipsStandardDeviation, 0.5];

lb = -inf(size(theta0));
lb(4) = 0.025;
lb(6:8) = 0;
ub = inf(size(theta0));
theta0 = clip(theta0, lb, ub);

%% Set the initial covariance matrix (see footnote 6)
Cov0 = 0.2*eye( 3 );
[estParams, logL, FilteredStates, SmoothedStates, Cov0, optimization] = ...
    rstar.utils.fitStateSpace(y_data, theta0, lb, ub, Cov0, ...
    @(parameters, covariance) paramMap(parameters, y_data, x_data, xi_00, ...
    covariance), OptimizationOptions=options.OptimizationOptions);

% Preserve the reference's detrended estimation/initialization convention,
% but return current and lagged potential-output states in actual levels.
trendAdjustment = [(1:T)', (0:T-1)', (-1:T-2)'] * estParams(5);
FilteredStates = FilteredStates + trendAdjustment;
SmoothedStates = SmoothedStates + trendAdjustment;

potential_filtered = FilteredStates(:,1)/100;
output_gap_filtered = y_data(:,1) - potential_filtered*100;
potential_smoothed = SmoothedStates(:,1)/100;
output_gap_smoothed = y_data(:,1) - potential_smoothed*100;

results.theta = estParams;
results.logLikelihood = logL;
results.States = struct('filtered', FilteredStates, 'smoothed', SmoothedStates);
results.xi0 = xi_00;
results.Cov0 = Cov0;
results.potentialFiltered = potential_filtered;
results.outputGapFiltered = output_gap_filtered;
results.potentialSmoothed = potential_smoothed;
results.outputGapSmoothed = output_gap_smoothed;
results.optimization = optimization;

end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = paramMap(theta, Y, Z, xi_00, Cov_00)
%paramMap Map original-HLW stage-1 parameters to the state-space model.

% yt - A'Xt = H'xi_t + eps_t
% xi_t = Fxi_{t-1} + eta_t

ay1 = theta(1);
ay2 = theta(2);
bpi = theta(3);
by = theta(4);
g = theta(5);
sy_tilda = theta(6);
spi = theta(7);
sy_star = theta(8);

A = [1, 0, 0; 1, 0, 0; 0, 1, 0]; % F
B = zeros(3);
B(1,1) = sy_star; % B*B' = Q

C = [1, -ay1, -ay2; 0, -by, 0]; % H'
D = [sy_tilda, 0; 0, spi]; % D*D' = R

Ap = [ay1, by; ay2, 0; 0, bpi; 0, 1-bpi]; %A

Mean0 = xi_00;
Cov0 = Cov_00;

StateType = [2 2 2];

idx = (1:numel(Y(:,1)))';
Y(:,1) = Y(:,1) - idx*g;
Z(:,1) = Z(:,1) - (idx-1)*g;
Z(:,2) = Z(:,2) - (idx-2)*g;

DeflateY = Y - Z*Ap;

end


function results = stage2(logOutput, inflation, real_interest_rate, lambda_g, options)

setup = prepareStageData(logOutput, inflation, real_interest_rate);
T = setup.numberOfPeriods;
xi_00 = [setup.initialPotential; setup.initialGrowth(1)];
b_is = setup.isParameters;
b_ph = setup.phillipsParameters;
y_data = setup.observations;
x_data = [setup.outputLags, setup.realRateLags, setup.inflationLags, ones(T,1)];

theta0 = [b_is', -b_is(3), b_ph(1), b_ph(3), ...
    setup.isStandardDeviation, setup.phillipsStandardDeviation, 0.5];

lb = -inf(size(theta0));
lb(7) = 0.025;
lb(8:10) = 0;
ub = inf(size(theta0));
ub(3) = -0.0025;

theta0 = clip(theta0, lb, ub);

%% Set the initial covariance matrix (see footnote 6)
Cov0 = 0.2*eye( 4 );
[estParams, logL, FilteredStates, SmoothedStates, Cov0, optimization] = ...
    rstar.utils.fitStateSpace(y_data, theta0, lb, ub, Cov0, ...
    @(parameters, covariance) stage2ParamMap(parameters, y_data, x_data, ...
    lambda_g, xi_00, covariance), OptimizationOptions=options.OptimizationOptions);

trend_filtered = FilteredStates(:,4)*4;
potential_filtered = FilteredStates(:,1)/100;
output_gap_filtered = y_data(:,1) - potential_filtered*100;

trend_smoothed = SmoothedStates(:,4)*4;
potential_smoothed = [SmoothedStates(1,[3,2])'; SmoothedStates(:,1)];
output_gap_smoothed = 100*logOutput(3:(T+4)) - potential_smoothed;

results.y = output_gap_smoothed(3:end);
results.x = [output_gap_smoothed(2:end-1), output_gap_smoothed(1:end-2), (x_data(:,3)+x_data(:,4))/2, SmoothedStates(:,4), ones(T,1)];
results.theta = estParams;
results.logLikelihood = logL;
results.xi0 = xi_00;
results.Cov0 = Cov0;
results.States = struct('filtered', FilteredStates, 'smoothed', SmoothedStates);
results.trendFiltered = trend_filtered;
results.potentialFiltered = potential_filtered;
results.outputGapFiltered = output_gap_filtered;
results.trendSmoothed = trend_smoothed;
results.potentialSmoothed = potential_smoothed;
results.outputGapSmoothed = output_gap_smoothed;
results.optimization = optimization;
results.kappa = ones(T,1);

end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = stage2ParamMap(theta, Y, Z, lambda_g, xi_00, Cov_00)
%stage2ParamMap Map original-HLW stage-2 parameters to the state-space model.
ay1 = theta(1);
ay2 = theta(2);
ar = theta(3);
a0 = theta(4);
ag = theta(5);
bpi = theta(6);
by = theta(7);
sy_tilda = theta(8);
spi = theta(9);
sy_star = theta(10);

A = [1, 0, 0, 1; 1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 0, 1]; % F
B = zeros(4); % Q
B(1,1) = sy_star;
B(4,4) = (lambda_g*sy_star);

C = [1, -ay1, -ay2, ag; 0, -by, 0, 0]; % H'
D = [sy_tilda, 0; 0, spi]; % R

Ap = [ay1, by; ay2, 0; ar/2, 0; ar/2, 0; 0, bpi; 0, 1-bpi; a0, 0]; %A'

Mean0 = xi_00;
Cov0 = Cov_00;
StateType = [0, 0, 0, 2];

DeflateY = Y - Z*Ap;
end


function results = stage3(logOutput, inflation, real_interest_rate, lambda_g, lambda_z, options)

setup = prepareStageData(logOutput, inflation, real_interest_rate);
xi_00 = [setup.initialPotential; setup.initialGrowth; 0; 0];
b_is = setup.isParameters;
b_ph = setup.phillipsParameters;
y_data = setup.observations;
x_data = [setup.outputLags, setup.realRateLags, setup.inflationLags];

theta0 = [b_is(1:3)', b_ph(1), b_ph(3), ...
    setup.isStandardDeviation, setup.phillipsStandardDeviation, 0.7];

lb = -inf(size(theta0));
lb(5) = 0.025;
lb(6:8) = 0;
ub = inf(size(theta0));
ub(3) = -0.0025;

theta0 = clip(theta0, lb, ub);

%% Set the initial covariance matrix (see footnote 6)
Cov0 = 0.2*eye( 7 );
[estParams, logL, FilteredStates, SmoothedStates, Cov0, optimization] = ...
    rstar.utils.fitStateSpace(y_data, theta0, lb, ub, Cov0, ...
    @(parameters, covariance) stage3ParamMap(parameters, lambda_g, lambda_z, ...
    y_data, x_data, xi_00, covariance), ...
    OptimizationOptions=options.OptimizationOptions);

trend_filtered = FilteredStates(:,4)*4;
z_filtered = FilteredStates(:,6);
rstar_filtered = trend_filtered + z_filtered;
potential_filtered = FilteredStates(:,1)/100;
output_gap_filtered = y_data(:,1) - potential_filtered*100;

trend_smoothed = SmoothedStates(:,4)*4;
z_smoothed = SmoothedStates(:,6);
rstar_smoothed = trend_smoothed + z_smoothed;
potential_smoothed = SmoothedStates(:,1)/100;
output_gap_smoothed = y_data(:,1) - potential_smoothed*100;

results.rstarFiltered = rstar_filtered;
results.trendFiltered = trend_filtered;
results.zFiltered = z_filtered;
results.potentialFiltered = potential_filtered;
results.outputGapFiltered = output_gap_filtered;
results.rstarSmoothed = rstar_smoothed;
results.trendSmoothed = trend_smoothed;
results.zSmoothed = z_smoothed;
results.potentialSmoothed = potential_smoothed;
results.outputGapSmoothed = output_gap_smoothed;
results.theta = estParams;
results.logLikelihood = logL;
results.states = struct('filtered', FilteredStates, 'smoothed', SmoothedStates);
results.xi0 = xi_00;
results.Cov0 = Cov0;
results.y_data = y_data;
results.theta0 = theta0;
results.optimization = optimization;

end

function setup = prepareStageData(logOutput, inflation, realRate)
%prepareStageData Share original-HLW initialization and lag construction.

numberOfPeriods = numel(logOutput) - 4;
design = [ones(numel(logOutput),1), (1:numel(logOutput))'];
[~, outputResiduals, ~] = rstar.utils.ols(design, logOutput);
outputGap = outputResiduals * 100;
trend = hpfilter(logOutput, Smoothing=36000);
growth = diff(trend);
outputLags = [100 * logOutput(4:end-1), 100 * logOutput(3:end-2)];
inflationLags = [inflation(4:end-1), ...
    (inflation(3:end-2) + inflation(2:end-3) + inflation(1:end-4)) / 3];

isRegressors = [outputGap(4:end-1), outputGap(3:end-2)];
realRateLags = [];
if ~isempty(realRate)
    realRateLags = [realRate(4:end-1), realRate(3:end-2)];
    isRegressors = [isRegressors, ...
        (realRateLags(:,1) + realRateLags(:,2)) / 2, ones(numberOfPeriods,1)];
end
[isParameters, ~, isStandardDeviation] = rstar.utils.ols(isRegressors, outputGap(5:end));
[phillipsParameters, ~, phillipsStandardDeviation] = ...
    rstar.utils.ols([inflationLags, outputGap(4:end-1)], inflation(5:end));

setup = struct("numberOfPeriods", numberOfPeriods, ...
    "observations", [100 * logOutput(5:end), inflation(5:end)], ...
    "outputLags", outputLags, "realRateLags", realRateLags, "inflationLags", inflationLags, ...
    "initialPotential", 100 * trend(4:-1:2), "initialGrowth", growth(3:-1:2) * 100, ...
    "isParameters", isParameters, "isStandardDeviation", isStandardDeviation, ...
    "phillipsParameters", phillipsParameters, "phillipsStandardDeviation", phillipsStandardDeviation);
end

function [A, B, C, D, Mean0, Cov0, StateType, DeflateY] = stage3ParamMap(theta, lambda_g, lambda_z, Y, Z, xi_00, Cov_00)
%stage3ParamMap Map original-HLW stage-3 parameters to the state-space model.
    ay1 = theta(1);
    ay2 = theta(2);
    ar = theta(3);
    bpi = theta(4);    
    by = theta(5);
    sy_tilda = theta(6);
    spi = theta(7);
    sy_star = theta(8);

    A = [
        1, 0, 0, 1, 0, 0, 0; 
        1, 0, 0, 0, 0, 0, 0;
        0, 1, 0, 0, 0, 0, 0;
        0, 0, 0, 1, 0, 0, 0;
        0, 0, 0, 1, 0, 0, 0;
        0, 0, 0, 0, 0, 1, 0;
        0, 0, 0, 0, 0, 1, 0]; % F

    B = rstar.internal.hlwStage3InnovationFactor(lambda_g,lambda_z,sy_star,sy_tilda,ar);
 
    C = [1, -ay1, -ay2, -ar*2, -ar*2, -ar/2, -ar/2; 0, -by, 0, 0, 0, 0, 0]; % H'
    D = [sy_tilda, 0; 0, spi]; % R

    Ap = [ay1, by; ay2, 0; ar/2, 0; ar/2, 0; 0, bpi; 0, 1-bpi]; %A'

    Mean0 = xi_00;
    Cov0 = Cov_00;
    StateType = [0, 0, 0, 2, 2, 0, 0];
    
    DeflateY = Y - Z*Ap;
end
