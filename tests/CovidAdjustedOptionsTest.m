% Copyright 2026 The MathWorks, Inc.

classdef CovidAdjustedOptionsTest < matlab.unittest.TestCase
    %CovidAdjustedOptionsTest Unit tests for shared COVID-adjusted settings.

    methods (Test, TestTags = {'Shared', 'Unit'})
        function testRejectsUnsupportedStandardErrors(testCase)
            for modelName = ["LW2023", "HLW2023"]
                testCase.verifyError(@() rstarOptions(modelName,RunStandardErrors=true), ...
                    "rstar:CovidAdjustedOptions:UnsupportedStandardErrors");
                options = rstarOptions(modelName);
                testCase.verifyFalse(options.RunStandardErrors);
                testCase.verifyError(@() setStandardErrors(options), ...
                    "rstar:CovidAdjustedOptions:UnsupportedStandardErrors");
            end
        end
        function testModelSpecificDefaults(testCase)
            hlwOptions = rstar.HLW2023Options();
            lwOptions = rstar.LW2023Options();

            testCase.verifyEqual(hlwOptions.ModelName, "HLW2023");
            testCase.verifyEqual(lwOptions.ModelName, "LW2023");
            testCase.verifyTrue(isnat(hlwOptions.SampleEnd));
            testCase.verifyTrue(isnat(lwOptions.SampleEnd));
            testCase.verifyEqual(hlwOptions.KappaInputs, lwOptions.KappaInputs);
            testCase.verifyEqual(rstar.HLW2023Options.defaultKappaInputs(), ...
                rstar.CovidAdjustedOptions.defaultKappaInputs());
        end

        function testNameValueOverride(testCase)
            options = rstar.LW2023Options(SampleStart=datetime(1970, 1, 1), ...
                SampleEnd=datetime(2025, 1, 1), UseKappa=false);

            testCase.verifyEqual(options.SampleStart, datetime(1970, 1, 1));
            testCase.verifyEqual(options.SampleEnd, datetime(2025, 1, 1));
            testCase.verifyFalse(options.UseKappa);
        end

        function testAcceptsCustomOptimizationOptions(testCase)
            optimizationOptions = rstar.utils.maximumLikelihoodOptions( ...
                MaxIterations=10000, MaxFunctionEvaluations=25000);
            options = rstar.HLW2023Options(OptimizationOptions=optimizationOptions);

            testCase.verifyEqual(options.OptimizationOptions.MaxIterations, 10000);
            testCase.verifyEqual(options.OptimizationOptions.MaxFunctionEvaluations, 25000);
        end

        function testFixedPhiIsRequiredWhenNotEstimated(testCase)
            for modelName = ["LW2023", "HLW2023"]
                testCase.verifyError(@() rstarOptions(modelName, EstimatePhi=false), ...
                    "rstar:CovidAdjustedOptions:MissingFixedPhi");
                options = rstarOptions(modelName, EstimatePhi=false, FixedPhi=2);
                testCase.verifyFalse(options.EstimatePhi);
                testCase.verifyEqual(options.FixedPhi, 2);
                testCase.verifyEqual(options.ModelName, modelName);
            end
        end

        function testRejectsConflictingPhiSettings(testCase)
            for modelName = ["LW2023", "HLW2023"]
                testCase.verifyError(@() rstarOptions(modelName, FixedPhi=2), ...
                    "rstar:CovidAdjustedOptions:ConflictingPhiSettings");
            end
        end
    end
end

function setStandardErrors(options)
options.RunStandardErrors = true;
end
