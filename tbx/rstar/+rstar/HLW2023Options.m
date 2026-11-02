classdef HLW2023Options < rstar.CovidAdjustedOptions
    %HLW2023Options Settings for the COVID-adjusted HLW 2023 specification.
    %
    %   Copyright 2026 The MathWorks, Inc.

    methods
        function obj = HLW2023Options(nvArgs)
            %HLW2023Options Construct options with name-value settings.

            arguments
                nvArgs.?rstar.CovidAdjustedOptions
            end

            obj = obj.applyOptions(nvArgs, "HLW2023");
        end
    end
end
