function valid = isQuarterlyDates(dates)
%isQuarterlyDates Recognize complete, sorted calendar-quarter starts.

% Copyright 2026 The MathWorks, Inc.

valid = issorted(dates) && isregular(dates, "Quarters") && ...
    all(dates == dateshift(dates, "start", "quarter"));
end
