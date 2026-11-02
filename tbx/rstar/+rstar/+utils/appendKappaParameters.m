function [parameters, lowerBounds, upperBounds, schedule] = appendKappaParameters( ...
        parameters, lowerBounds, upperBounds, numberOfPeriods, options)
%appendKappaParameters Append kappa parameters and create their period schedule.
%
%   KappaInputs must contain Name, StartDate, EndDate, InitialValue,
%   LowerBound, and UpperBound. StartDate and EndDate identify inclusive
%   calendar-quarter intervals.
%
%   Copyright 2026 The MathWorks, Inc.

arguments
    parameters {mustBeNumeric, mustBeFinite, mustBeReal}
    lowerBounds {mustBeNumeric, mustBeReal}
    upperBounds {mustBeNumeric, mustBeReal}
    numberOfPeriods (1,1) double {mustBeInteger, mustBeReal, mustBePositive}
    options.KappaInputs table
    options.SampleStart (1,1) datetime
    options.UseKappa (1,1) logical
end

schedule = zeros(numberOfPeriods, 1);
if ~isvector(parameters) || ~isequal(size(parameters),size(lowerBounds),size(upperBounds)) || ...
        any(isnan(lowerBounds)) || any(isnan(upperBounds)) || ...
        any(lowerBounds > parameters) || any(parameters > upperBounds)
    error("rstar:utils:appendKappaParameters:InvalidParameterBounds", ...
        "Parameters and bounds must be matching vectors with lower <= initial <= upper.");
end
if ~options.UseKappa
    return
end
if isnat(options.SampleStart) || options.SampleStart ~= dateshift(options.SampleStart,"start","quarter")
    error("rstar:utils:appendKappaParameters:InvalidSampleStart", ...
        "SampleStart must be a nonmissing calendar-quarter start.");
end

requiredVariables = ["Name", "StartDate", "EndDate", "InitialValue", ...
    "LowerBound", "UpperBound"];
variableNames = string(options.KappaInputs.Properties.VariableNames);
missingVariables = setdiff(requiredVariables, variableNames);
if ~isempty(missingVariables)
    error("rstar:utils:appendKappaParameters:MissingKappaInputs", ...
        "KappaInputs must contain: %s.", strjoin(requiredVariables, ", "));
end
if ~isdatetime(options.KappaInputs.StartDate) || ...
        ~isdatetime(options.KappaInputs.EndDate) || ...
        any(ismissing(options.KappaInputs.StartDate)) || ...
        any(ismissing(options.KappaInputs.EndDate)) || ...
        any(options.KappaInputs.EndDate < options.KappaInputs.StartDate) || ...
        any(options.KappaInputs.StartDate ~= dateshift(options.KappaInputs.StartDate,"start","quarter")) || ...
        any(options.KappaInputs.EndDate ~= dateshift(options.KappaInputs.EndDate,"start","quarter"))
    error("rstar:utils:appendKappaParameters:InvalidKappaDates", ...
        "Kappa start and end dates must be nonmissing and ordered.");
end
names = string(options.KappaInputs.Name);
if numel(names) ~= height(options.KappaInputs) || any(ismissing(names) | strlength(strtrim(names))==0) || ...
        numel(unique(names)) ~= numel(names)
    error("rstar:utils:appendKappaParameters:InvalidKappaNames", "Kappa names must be nonempty and unique.");
end
values = options.KappaInputs{:, ["InitialValue","LowerBound","UpperBound"]};
if ~isnumeric(values) || ~isreal(values) || any(isnan(values),"all") || ...
        any(~isfinite(values(:,1:2)),"all") || any(values<=0,"all") || ...
        any(values(:,2)>values(:,1) | values(:,1)>values(:,3))
    error("rstar:utils:appendKappaParameters:InvalidKappaBounds", ...
        "Kappa values/bounds must be real and positive with lower <= initial <= upper.");
end
for index = 1:height(options.KappaInputs)
    others = index+1:height(options.KappaInputs);
    if any(options.KappaInputs.StartDate(others)<=options.KappaInputs.EndDate(index) & ...
            options.KappaInputs.EndDate(others)>=options.KappaInputs.StartDate(index))
        error("rstar:utils:appendKappaParameters:OverlappingKappaIntervals", ...
            "Kappa intervals must not overlap.");
    end
end

for index = 1:height(options.KappaInputs)
    kappa = options.KappaInputs(index,:);
    startIndex = quarterIndex(kappa.StartDate, options.SampleStart);
    endIndex = quarterIndex(kappa.EndDate, options.SampleStart);
    activeIndex = max(startIndex, 1):min(endIndex, numberOfPeriods);
    if isempty(activeIndex)
        continue % Do not append unidentifiable, entirely inactive parameters.
    end
    parameterIndex = numel(parameters) + 1;
    parameters(parameterIndex) = kappa.InitialValue;
    lowerBounds(parameterIndex) = kappa.LowerBound;
    upperBounds(parameterIndex) = kappa.UpperBound;
    schedule(activeIndex) = parameterIndex;
end
end

function index = quarterIndex(date, sampleStart)
index = (year(date) - year(sampleStart)) * 4 + ...
    quarter(date) - quarter(sampleStart) + 1;
end
