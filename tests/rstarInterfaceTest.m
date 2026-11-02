% Copyright 2026 The MathWorks, Inc.

classdef rstarInterfaceTest < matlab.unittest.TestCase
    %rstarInterfaceTest Tests for the public model and options factories.

    properties (TestParameter)
        modelName = {"LW", "LW2023", "HLW", "HLW2023"}
    end

    methods (Test, TestTags = {'Shared', 'Unit'})
        function testOptionsFactoryReturnsModelSpecificClasses(testCase)
            lw = rstarOptions("LW");
            lw2023 = rstarOptions("LW2023");
            hlw = rstarOptions("HLW");
            hlw2023 = rstarOptions("HLW2023");

            testCase.verifyClass(lw, "rstar.LWOptions");
            testCase.verifyClass(lw2023, "rstar.LW2023Options");
            testCase.verifyClass(hlw, "rstar.HLWOptions");
            testCase.verifyClass(hlw2023, "rstar.HLW2023Options");
        end

        function testFactoryReturnsHLWModel(testCase)
            model = rstar("HLW");

            testCase.verifyClass(model, "rstar.HLWModel");
            testCase.verifyEqual(model.Name, "HLW");
        end

        function testFactoryReturnsHLW2023Model(testCase)
            model = rstar("HLW2023");

            testCase.verifyClass(model, "rstar.HLW2023Model");
            testCase.verifyEqual(model.Name, "HLW2023");
        end

        function testFactoryRejectsOptionsFromAnotherModel(testCase)
            options = rstarOptions("HLW2023");

            testCase.verifyError(@() rstar("HLW", options), ...
                "rstar:Options:IncompatibleModel");
        end

        function testAllModelsAcceptOptimizationOptions(testCase, modelName)
            optimizationOptions = rstar.utils.maximumLikelihoodOptions( ...
                MaxIterations=10000);

            options = rstarOptions(modelName, ...
                OptimizationOptions=optimizationOptions);

            testCase.verifyEqual(options.OptimizationOptions.MaxIterations, 10000);
        end

        function testOptionsOverridesPreserveOtherDefaults(testCase, modelName)
            defaults = rstarOptions(modelName);
            options = rstarOptions(modelName, Verbose=false);
            testCase.verifyEqual(options.ModelName, modelName);
            testCase.verifyFalse(options.Verbose);
            testCase.verifyEqual(options.OptimizationOptions, defaults.OptimizationOptions);

            if modelName ~= "HLW"
                options = rstarOptions(modelName, ISCurveUpperBound=-0.01, ...
                    PhillipsCurveLowerBound=0.05, Verbose=false);
                testCase.verifyEqual(options.ISCurveUpperBound, -0.01);
                testCase.verifyEqual(options.PhillipsCurveLowerBound, 0.05);
                testCase.verifyFalse(options.Verbose);
            end
        end

        function testOptionsHaveIndependentOptimizerSettings(testCase, modelName)
            first = rstarOptions(modelName);
            second = rstarOptions(modelName);
            optimizer = first.OptimizationOptions;
            optimizer.MaxIterations = 123;
            first.OptimizationOptions = optimizer;

            testCase.verifyEqual(first.OptimizationOptions.MaxIterations, 123);
            testCase.verifyEqual(second.OptimizationOptions, ...
                rstar.utils.maximumLikelihoodOptions());
            fresh = rstarOptions(modelName);
            testCase.verifyEqual(fresh.OptimizationOptions, second.OptimizationOptions);
        end

        function testModelsValidateRequiredInputVariables(testCase, modelName)
            model = rstar(modelName);
            identifier = "rstar:" + modelName + "Model:MissingVariables";
            testCase.verifyError(@() model.estimate(table()), identifier);

            data = modelData(modelName);
            variableNames = string(data.Properties.VariableNames);
            for variableName = variableNames(variableNames ~= "date")
                incomplete = removevars(data, variableName);
                testCase.verifyError(@() model.estimate(incomplete), identifier);
            end
        end

        function testModelsRejectInvalidMeasurements(testCase, modelName)
            model = rstar(modelName);
            data = modelData(modelName);
            invalidValues = {NaN(24, 1), Inf(24, 1), ...
                complex(ones(24, 1), ones(24, 1)), ...
                repmat("invalid", 24, 1), ones(24, 2)};
            variableNames = string(data.Properties.VariableNames);
            for variableName = variableNames(variableNames ~= "date")
                for index = 1:numel(invalidValues)
                    invalid = data;
                    invalid.(variableName) = invalidValues{index};
                    testCase.verifyError(@() model.estimate(invalid), ...
                        "rstar:Model:InvalidMeasurement");
                end
            end
        end

        function testModelsRejectInvalidDates(testCase, modelName)
            model = rstar(modelName);
            data = modelData(modelName);
            missingDates = data.date;
            missingDates(5) = NaT;
            duplicateDates = data.date;
            duplicateDates(5) = duplicateDates(4);
            skippedDates = data.date;
            skippedDates(5:end) = skippedDates(5:end) + calquarters(1);
            invalidDates = {(1:24)', missingDates, flipud(data.date), ...
                duplicateDates, skippedDates, data.date + caldays(1)};
            for index = 1:numel(invalidDates)
                invalid = data;
                invalid.date = invalidDates{index};
                testCase.verifyError(@() model.estimate(invalid), ...
                    "rstar:Model:InvalidDates");
                if isdatetime(invalid.date)
                    invalid = table2timetable(invalid, RowTimes="date");
                    testCase.verifyError(@() model.estimate(invalid), ...
                        "rstar:Model:InvalidDates");
                end
            end
            data.Time = data.date;
            testCase.verifyError(@() model.estimate(data), ...
                "rstar:Model:AmbiguousDate");
        end

        function testWorkflowAcceptsTableAndTimetableDates(testCase)
            data = modelData("HLW");
            for dateName = ["date", "Date", "time", "Time"]
                model = WorkflowTestModel();
                result = model.estimate(renamevars(data, "date", dateName));
                testCase.verifyEqual(result.model, "HLW");
                testCase.verifyTrue(model.IsEstimated);
            end
            model = WorkflowTestModel();
            result = model.estimate(table2timetable(data, RowTimes="date"));
            testCase.verifyEqual(result.model, "HLW");
            testCase.verifyEqual(model.Data.Properties.RowTimes, data.date);
        end

        function testLWRetainsPresampleValidation(testCase)
            model = rstar("LW");
            data = modelData("LW");
            testCase.verifyError(@() model.estimate(data(1:16, :)), ...
                "rstar:LWModel:InsufficientData");
        end
    end
end

function data = modelData(modelName)
%modelData Build finite inputs without running any numerical estimation.

dates = datetime(2000, 1, 1) + calquarters((0:23)');
values = (1:24)';
data = table(dates, values, values, values, values, ...
    VariableNames=["date", "gdp.log", "inflation", "inflation.expectations", "interest"]);
if startsWith(modelName, "LW")
    data.("oil.price.inflation") = values;
    data.("import.price.inflation") = values;
end
if endsWith(modelName, "2023")
    data.("covid.ind") = zeros(24, 1);
end
end
