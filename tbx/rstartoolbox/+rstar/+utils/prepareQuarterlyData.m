function [data, options] = prepareQuarterlyData(data, options, numberOfPresampleQuarters)
%prepareQuarterlyData Validate and select quarterly data for 2023 models.
%
%   [data, options] = rstar.utils.prepareQuarterlyData(data, options, ...
%   numberOfPresampleQuarters)
%   accepts a timetable whose row times are the observation dates. It returns
%   the selected timetable. If
%   SampleStart or SampleEnd is NaT, the returned options set it to the
%   earliest estimable and final available quarters, respectively.

%   Copyright 2026 The MathWorks, Inc.

arguments
    data timetable
    options (1,1) rstar.CovidAdjustedOptions
    numberOfPresampleQuarters (1,1) double {mustBeInteger, mustBeNonnegative}
end

date = data.Properties.RowTimes;

if any(ismissing(date))
    error("rstar:utils:prepareQuarterlyData:MissingDateValue", ...
        "The date variable must not contain missing values.");
end
if ~issorted(date)
    error("rstar:utils:prepareQuarterlyData:UnsortedDates", ...
        "The date variable must be sorted in ascending order.");
end
if ~isregular(date, "Quarters")
    error("rstar:utils:prepareQuarterlyData:IrregularDates", ...
        "The date variable must have one observation per quarter.");
end

sampleStart = options.SampleStart;
if any(date ~= dateshift(date,"start","quarter")) || ...
        (~isnat(sampleStart) && sampleStart ~= dateshift(sampleStart,"start","quarter")) || ...
        (~isnat(options.SampleEnd) && options.SampleEnd ~= dateshift(options.SampleEnd,"start","quarter"))
    error("rstar:utils:prepareQuarterlyData:InvalidQuarterStart", ...
        "Input dates and explicit bounds must identify calendar-quarter starts.");
end
if isnat(sampleStart)
    sampleStart = date(1) + calquarters(numberOfPresampleQuarters);
    options.SampleStart = sampleStart;
end
if isnat(options.SampleEnd)
    options.SampleEnd = date(end);
end

firstDate = sampleStart - calquarters(numberOfPresampleQuarters);
keep = isbetween(date, firstDate, options.SampleEnd);
data = data(keep,:);

minimumObservations = numberOfPresampleQuarters + 9;
sampleStartIndex = numberOfPresampleQuarters + 1;
if height(data) < minimumObservations || ...
        data.Properties.RowTimes(sampleStartIndex) ~= sampleStart
    error("rstar:utils:prepareQuarterlyData:MissingPresample", ...
        "Data must include the required quarterly presample before SampleStart.");
end
if ismember("covid.ind",string(data.Properties.VariableNames)) && options.EstimatePhi && ...
        all(data.("covid.ind")(max(1,numberOfPresampleQuarters-1):end)==0)
    % Resolve the inactive coefficient only for this run, not the requested options.
    options.EstimatePhi = false;
    options.FixedPhi = 0;
end
end
