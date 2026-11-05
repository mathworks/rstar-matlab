% Copyright 2026 The MathWorks, Inc.
classdef LW2023WorkflowTestModel < rstar.LW2023Model
    %LW2023WorkflowTestModel Exercise real preparation without numerical fits.
    properties
        FailStage = false
    end
    methods
        function obj = LW2023WorkflowTestModel(options)
            obj@rstar.LW2023Model(options);
        end
    end
    methods (Access = protected)
        function stage = estimateStage1(obj, data)
            if obj.FailStage
                error("rstar:test:StageFailure","Deliberate stage failure.");
            end
            stage = struct("logLikelihood",0,"options",obj.EstimationOptions,"rows",height(data));
        end
        function stage = estimateStage2(obj, data, ~)
            stage = obj.estimateStage1(data);
        end
        function stage = estimateStage3(obj, data, ~, ~)
            stage = obj.estimateStage1(data);
        end
        function lambda = estimateLambdaG(~, ~)
            lambda = 0;
        end
        function lambda = estimateLambdaZ(~, ~)
            lambda = 0;
        end
    end
end
