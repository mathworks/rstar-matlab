classdef (Abstract) Model < handle
    %Model Abstract interface implemented by each published r-star model.
    %
    %   Copyright 2026 The MathWorks, Inc.

    properties
        Options = []
        Name string = ""
    end

    properties
        Verbose (1,1) logical = true
    end

    properties (SetAccess = protected)
        % Per-run settings; Options retains the user's automatic/fixed bounds.
        EstimationOptions = []
    end

    properties (SetAccess = private)
        Data = table
        Result = []
        Stage1 = []
        Stage2 = []
        Stage3 = []
        IsEstimated (1,1) logical = false
    end

    methods
        function obj = Model(options)
            %Model Construct a reusable model from compatible options.

            arguments
                options (1,1) rstar.Options
            end

            obj.Options = options;
            obj.Verbose = options.Verbose;
        end

        function result = estimate(obj, data)
            %estimate Run the model on one data vintage.

            arguments
                obj (1,1) rstar.Model
                data {mustBeA(data, ["table", "timetable"])}
            end

            obj.validateData(data);
            obj.Options.validateFor(obj.Name);
            measuredNames = intersect(string(data.Properties.VariableNames), ...
                ["gdp.log","inflation","inflation.expectations","interest", ...
                "oil.price.inflation","import.price.inflation","covid.ind"]);
            for measuredName = measuredNames
                values = data.(measuredName);
                if ~isnumeric(values) || ~isreal(values) || size(values,2)~=1 || any(~isfinite(values))
                    error("rstar:Model:InvalidMeasurement", ...
                        "Measurement %s must be a finite real numeric column.",measuredName);
                end
            end
            dateNames = string(data.Properties.VariableNames);
            dateNames = dateNames(ismember(lower(dateNames),["date","time"]));
            if numel(dateNames)>1
                error("rstar:Model:AmbiguousDate","Provide a single date or time column.");
            end
            if isscalar(dateNames)
                dates = data.(dateNames);
                if ~isQuarterlyDates(dates)
                    error("rstar:Model:InvalidDates", ...
                        "Dates must be sorted, complete, nonmissing calendar-quarter starts.");
                end
            end
            if istimetable(data)
                dates = data.Properties.RowTimes;
                if ~isQuarterlyDates(dates)
                    error("rstar:Model:InvalidDates","Timetable row times must be complete calendar-quarter starts.");
                end
            end
            previousOptions = obj.EstimationOptions;
            obj.EstimationOptions = obj.Options;
            try
                estimationData = obj.prepareData(data);

                obj.logStageStart(1);
                phase = 1;
                stage1 = obj.estimateStage1(estimationData);
                lambdaG = obj.estimateLambdaG(stage1);
                obj.logStageComplete(1, stage1.logLikelihood, lambdaG);

                obj.logStageStart(2);
                phase = 2;
                stage2 = obj.estimateStage2(estimationData, lambdaG);
                lambdaZ = obj.estimateLambdaZ(stage2);
                obj.logStageComplete(2, stage2.logLikelihood, lambdaZ);

                obj.logStageStart(3);
                phase = 3;
                stage3 = obj.estimateStage3(estimationData, lambdaG, lambdaZ);
                obj.logStageComplete(3, stage3.logLikelihood);

                result = struct("stage1", stage1, "stage2", stage2, ...
                    "stage3", stage3, "lambdaG", lambdaG, "lambdaZ", lambdaZ);
                result.model = obj.Name;
                result.options = obj.EstimationOptions;
                % Lightweight custom workflow models may return diagnostics only.
                if isfield(stage3,"theta")
                    for stageNumber = 1:3
                        stageName = "stage"+stageNumber;
                        result.(stageName) = rstar.internal.describeStage( ...
                            result.(stageName),estimationData,obj.Name,stageNumber);
                    end
                    result.series = result.stage3.series;
                end

                obj.Data = data;
                obj.Result = result;
                obj.Stage1 = result.stage1;
                obj.Stage2 = result.stage2;
                obj.Stage3 = result.stage3;
                obj.IsEstimated = true;
            catch exception
                obj.EstimationOptions = previousOptions;
                if strcmp(exception.identifier,"rstar:estimation:UnsuccessfulOptimization")
                    enriched = MException(exception.identifier,"%s stage %d failed: %s", ...
                        obj.Name,phase,exception.message);
                    enriched = addCause(enriched,exception);
                    throw(enriched)
                end
                rethrow(exception)
            end
        end
    end

    methods (Abstract, Access = protected)
        validateData(obj, data)
        stage = estimateStage1(obj, data)
        stage = estimateStage2(obj, data, lambdaG)
        stage = estimateStage3(obj, data, lambdaG, lambdaZ)
    end

    methods (Access = protected)
        function validateRequiredVariables(obj, data, requiredVariables)
            %validateRequiredVariables Check a model's input schema at entry.

            if ~all(ismember(requiredVariables, string(data.Properties.VariableNames)))
                error("rstar:" + obj.Name + "Model:MissingVariables", ...
                    "Input data must contain: %s.", ...
                    strjoin(requiredVariables, ", "));
            end
        end

        function data = prepareData(~, data)
            if istimetable(data)
                data = timetable2table(data,ConvertRowTimes=true);
                data.Properties.VariableNames{1} = 'date';
            end
        end

        function lambda = estimateLambdaG(~, stage)
            lambda = rstar.utils.expwaldstat(400 * diff(stage.potentialSmoothed), ...
                ones(numel(stage.potentialSmoothed) - 1, 1));
        end

        function lambda = estimateLambdaZ(~, stage)
            weights = 1 ./ stage.kappa.^2;
            lambda = rstar.utils.expwaldstat(stage.y, stage.x, Weights=weights);
        end

        function logStageStart(obj, stageNumber)
            if obj.Verbose
                fprintf("Estimating %s Stage %d...\n", obj.Name, stageNumber);
            end
        end

        function logStageComplete(obj, stageNumber, logLikelihood, lambda)
            if ~obj.Verbose
                return
            end
            if nargin < 4
                fprintf("Stage %d complete: log likelihood = %.4f\n", ...
                    stageNumber, logLikelihood);
            elseif stageNumber == 1
                fprintf("Stage 1 complete: log likelihood = %.4f, lambda_g = %.6f\n", ...
                    logLikelihood, lambda);
            else
                fprintf("Stage 2 complete: log likelihood = %.4f, lambda_z = %.6f\n", ...
                    logLikelihood, lambda);
            end
        end
    end
end

function valid = isQuarterlyDates(dates)
%isQuarterlyDates Recognize complete, sorted calendar-quarter starts.

valid = isdatetime(dates) && ~any(isnat(dates)) && issorted(dates) && ...
    isregular(dates, "Quarters") && all(dates == dateshift(dates, "start", "quarter"));
end
