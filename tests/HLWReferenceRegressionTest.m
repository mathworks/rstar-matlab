classdef HLWReferenceRegressionTest < matlab.unittest.TestCase
    %HLWReferenceRegressionTest Compare a full original-HLW fit with frozen R output.

    % Copyright 2026 The MathWorks, Inc.

    properties
        FixtureFolder
        Provenance
        Result
    end

    methods (TestClassSetup)
        function estimateFrozenReferenceSample(testCase)
            testCase.FixtureFolder = fullfile(fileparts(mfilename("fullpath")), "fixtures");
            testCase.Provenance = jsondecode(fileread(fullfile(testCase.FixtureFolder, ...
                "hlw-original-2019q2-provenance.json")));

            data = readtimetable('https://www.newyorkfed.org/medialibrary/media/research/economists/williams/data/Holston_Laubach_Williams_current_estimates.xlsx', ...
                'Sheet','US input data', VariableNamingRule = 'preserve');
            data( data.date > datetime(2019,4,1) , :) = [];
            data.("covid.ind") = [];

            options = rstarOptions("HLW", Verbose=false);
            testCase.Result = rstar("HLW", options).estimate(data);
        end
    end

    methods (Test, TestTags = {'HLW', 'Integration'})
        function testIndependentFitsConvergeAndSignalRatiosMatch(testCase)
            reference = readtable(fullfile(testCase.FixtureFolder, "hlw-original-2019q2-signal-ratios.csv"));
            testCase.verifyFalse(testCase.Provenance.reference.standardErrors);
            for stageNumber = 1:3
                stage = testCase.Result.("stage" + stageNumber);
                testCase.verifyTrue(stage.optimization.preliminary.Successful);
                testCase.verifyTrue(stage.optimization.final.Successful);
            end
            testCase.verifyEqual(testCase.Result.lambdaG, reference.lambda_g, ...
                AbsTol=testCase.Provenance.tolerances.signal_ratios);
            testCase.verifyEqual(testCase.Result.lambdaZ, reference.lambda_z, ...
                AbsTol=testCase.Provenance.tolerances.signal_ratios);
        end

        function testAllStageParametersAndLikelihoodsMatch(testCase)
            likelihoods = readtable(fullfile(testCase.FixtureFolder, "hlw-original-2019q2-likelihoods.csv"));
            scaleIndices = {6:8, 8:10, 6:8};
            for stageNumber = 1:3
                stage = testCase.Result.("stage" + stageNumber);
                reference = readtable(fullfile(testCase.FixtureFolder, ...
                    "hlw-original-2019q2-stage"+stageNumber+"-parameters.csv"));
                parameters = reference.estimate;
                % The original R optimizer leaves scale signs unrestricted.
                parameters(scaleIndices{stageNumber}) = abs(parameters(scaleIndices{stageNumber}));
                testCase.verifyEqual(stage.theta(:), parameters, ...
                    AbsTol=testCase.Provenance.tolerances.parameters);
                testCase.verifyEqual(stage.logLikelihood, likelihoods.log_likelihood(stageNumber), ...
                    AbsTol=testCase.Provenance.tolerances.log_likelihood);
            end
        end

        function testAllStageFilteredAndSmoothedStatesMatch(testCase)
            for stageNumber = 1:3
                stage = testCase.Result.("stage" + stageNumber);
                for kind = ["filtered", "smoothed"]
                    reference = readtable(fullfile(testCase.FixtureFolder, ...
                        "hlw-original-2019q2-stage"+stageNumber+"-"+kind+"-states.csv"));
                    testCase.verifyEqual(stage.series.Date, reference.date);
                    testCase.verifyEqual(stage.stateEstimates.(kind), reference{:,2:end}, ...
                        AbsTol=testCase.Provenance.tolerances.states);
                end
            end
        end

        function testAllStageDerivedSeriesMatchWithLegacyUnitsAligned(testCase)
            names = ["rstar", "trend", "z", "output_gap", "potential"];
            for stageNumber = 1:3
                stage = testCase.Result.("stage" + stageNumber);
                reference = readtable(fullfile(testCase.FixtureFolder, ...
                    "hlw-original-2019q2-stage"+stageNumber+"-series.csv"));
                [found, positions] = ismember(stage.series.Date, reference.date);
                testCase.assertTrue(all(found));
                for name = names
                    for kind = ["filtered", "smoothed"]
                        referenceName = name + "_" + kind;
                        if ~ismember(referenceName, string(reference.Properties.VariableNames))
                            continue
                        end
                        actualName = name;
                        if name == "output_gap"
                            actualName = "outputGap";
                        end
                        actualName = actualName + upper(extractBefore(kind,2)) + extractAfter(kind,1);
                        values = reference.(referenceName)(positions);
                        tolerance = testCase.Provenance.tolerances.percentage_point_series;
                        if name == "potential"
                            tolerance = testCase.Provenance.tolerances.potential_log_gdp;
                            if stageNumber == 2 && kind == "smoothed"
                                values = values/100;
                            end
                        end
                        testCase.verifyEqual(stage.series.(actualName), values, AbsTol=tolerance);
                    end
                end
            end
        end
    end
end
