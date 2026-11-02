classdef HLWOptions < rstar.Options
    %HLWOptions Settings for the original HLW specification.
    %
    %   Copyright 2026 The MathWorks, Inc.
    methods
        function obj = HLWOptions(nvArgs)
            %HLWOptions Construct settings for the original HLW specification.

            arguments
                nvArgs.?rstar.HLWOptions
            end

            obj = obj.applyOptions(nvArgs, "HLW");
        end
    end
end
