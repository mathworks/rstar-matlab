function stage = describeStage(stage,data,modelName,stageNumber)
%describeStage Add aligned public series and explicit metadata without
%changing legacy fields.

% Copyright 2026 The MathWorks, Inc.

arguments
    stage (1,1) struct
    data table
    modelName (1,1) string {mustBeMember(modelName,["LW","LW2023","HLW","HLW2023"])}
    stageNumber (1,1) double {mustBeMember(stageNumber,[1,2,3])}
end
isLW = startsWith(modelName,"LW");
isCovid = endsWith(modelName,"2023");
if isfield(stage,"filteredStates")
    states = struct("filtered",stage.filteredStates,"smoothed",stage.smoothedStates);
elseif isfield(stage,"States")
    states = stage.States;
else
    states = stage.states;
end
periods = size(states.filtered,1);
presample = 4+4*isLW;
if periods ~= height(data)-presample || size(states.smoothed,1)~=periods
    error("rstar:results:InvalidStageLength","State arrays do not match the estimation sample.");
end
names = string(data.Properties.VariableNames);
dateName = names(ismember(lower(names),["date","time"]));
dates = NaT(periods,1);
if isscalar(dateName)
    dates = data.(dateName)(presample+1:end);
end
stage.dates = dates;
stage.stateEstimates = states;
stateNames = ["potential","potentialLag1","potentialLag2"];
stateUnits = repmat("100*log GDP",1,3);
if stageNumber>1
    growthCount = stageNumber-1;
    if isCovid
        growthCount = 3;
    end
    growthNames = ["growth","growthLag1","growthLag2"];
    stateNames = [stateNames,growthNames(1:growthCount)];
    stateUnits = [stateUnits,repmat("100*log GDP per quarter",1,growthCount)];
    if stageNumber==3
        zNames = ["z","zLag1","zLag2"];
        stateNames = [stateNames,zNames(1:2+isCovid)];
        stateUnits = [stateUnits,repmat("annualized percentage points",1,2+isCovid)];
    end
end
stage.stateNames = stateNames;
stage.stateUnits = stateUnits;
if numel(stateNames) ~= size(states.filtered,2)
    error("rstar:results:InvalidStateMetadata","State names must match the physical state columns.");
end
if isfield(stage,"initialState")
    initialMean = stage.initialState;
elseif isfield(stage,"xi0")
    initialMean = stage.xi0;
elseif stageNumber==2
    initialMean = stage.stage2InitialState;
else
    initialMean = stage.stage3InitialState;
end
if ~isLW && stageNumber==1
    % HLW's legacy stage-1 mean is in detrended coordinates (F4 convention).
    initialMean = initialMean-[0;stage.theta(5);2*stage.theta(5)];
end
stage.initialMean = initialMean;
if ~isfield(stage,"initialCovariance")
    stage.initialCovariance = stage.Cov0;
end
stage.initialMeanUnits = stateUnits;

if isLW
    if stageNumber==1
        parameterNames = ["aY1","aY2","bPi1","bPi2To4","bY","bOil","bImport", ...
            "g","sigmaGap","sigmaInflation","sigmaPotential"];
    elseif stageNumber==2
        parameterNames = ["aY1","aY2","aR","a0","aG","bPi1","bPi2To4", ...
            "bY","bOil","bImport","sigmaGap","sigmaInflation","sigmaPotential"];
    else
        parameterNames = ["aY1","aY2","aR","bPi1","bPi2To4","bY","bOil", ...
            "bImport","c","sigmaGap","sigmaInflation","sigmaPotential"];
    end
else
    if stageNumber==1
        parameterNames = ["aY1","aY2","bPi","bY","g","sigmaGap","sigmaInflation","sigmaPotential"];
    elseif stageNumber==2
        parameterNames = ["aY1","aY2","aR","a0","aG","bPi","bY", ...
            "sigmaGap","sigmaInflation","sigmaPotential"];
    else
        parameterNames = ["aY1","aY2","aR","bPi","bY","sigmaGap","sigmaInflation","sigmaPotential"];
    end
end
if isCovid
    parameterNames = [parameterNames,"phi"];
    if ~isLW && stageNumber==3
        parameterNames = [parameterNames,"c"];
    end
end
extraCount = numel(stage.theta)-numel(parameterNames);
if extraCount<0
    error("rstar:results:InvalidParameterMetadata","Parameter names do not match the fitted vector.");
end
if extraCount>0
    parameterNames = [parameterNames,"kappa"+string(1:extraCount)];
end
stage.parameterNames = parameterNames;

potentialFiltered = states.filtered(:,1)/100;
potentialSmoothed = states.smoothed(:,1)/100;
gapFiltered = stage.outputGapFiltered(end-periods+1:end);
gapSmoothed = stage.outputGapSmoothed(end-periods+1:end);
series = table(dates,potentialFiltered,potentialSmoothed,gapFiltered,gapSmoothed, ...
    VariableNames=["Date","potentialFiltered","potentialSmoothed","outputGapFiltered","outputGapSmoothed"]);
units = ["","log GDP","log GDP","100*log GDP","100*log GDP"];
if stageNumber>1
    series.trendFiltered = stage.trendFiltered;
    series.trendSmoothed = stage.trendSmoothed;
    units = [units,"annualized percentage points","annualized percentage points"];
end
if stageNumber==3
    series.rstarFiltered = stage.rstarFiltered;
    series.rstarSmoothed = stage.rstarSmoothed;
    series.zFiltered = stage.zFiltered;
    series.zSmoothed = stage.zSmoothed;
    units = [units,repmat("annualized percentage points",1,4)];
end
series.Properties.VariableUnits = cellstr(units);
stage.series = series;
end
