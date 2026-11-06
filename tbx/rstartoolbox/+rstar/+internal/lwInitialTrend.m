function [trend,coefficients,knots] = lwInitialTrend(logOutput,data)
%lwInitialTrend Calendar-stable LW deterministic trend.

% Copyright 2026 The MathWorks, Inc.

arguments
    logOutput (:,1) double {mustBeFinite,mustBeReal}
    data timetable
end
numberOfObservations = numel(logOutput)-4;
timeIndex = (1:numberOfObservations)';
firstDate = data.Properties.RowTimes(5);
breaks = [datetime(1973,10,1),datetime(1995,4,1)];
knots = (year(breaks)-year(firstDate))*4+quarter(breaks)-quarter(firstDate)+1;
knots = knots(knots>1 & knots<numberOfObservations);
design = [ones(numberOfObservations,1),timeIndex,max(timeIndex-knots,0)];
coefficients = rstar.utils.ols(design,logOutput(5:end));
trend = design*coefficients;
end
