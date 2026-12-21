% Copyright 2026 The MathWorks, Inc.

classdef HLWPublishedResultsTest < matlab.unittest.TestCase
    %HLWPublishedResultsTest Compare HLW2023 with the published U.S. vintage.

    properties
        Result
        Input
        PublishedData
        PublishedParameters
    end

    methods (TestClassSetup)
        function estimatePublishedVintage(testCase)
            workbook = "https://www.newyorkfed.org/medialibrary/media/research/" + ...
                "economists/williams/data/Holston_Laubach_Williams_current_estimates.xlsx";
            testCase.Input = readtimetable(workbook, Sheet="US input data", RowTimes="date", ...
                VariableNamingRule="preserve", TextType="string");
            testCase.PublishedData = readtable(workbook, Sheet="HLW Estimates", ...
                VariableNamingRule="preserve", TextType="string");
            testCase.PublishedParameters = readtable(workbook, Sheet="Parameters", ...
                VariableNamingRule="preserve", TextType="string");
            optimizer = rstar.utils.maximumLikelihoodOptions(ScaleProblem=true);
            options = rstarOptions("HLW2023", SampleStart=datetime(1961, 1, 1), ...
                OptimizationOptions=optimizer, Verbose=false);
            testCase.Result = rstar("HLW2023", options).estimate(testCase.Input);
        end
    end

    methods (Test, TestTags = {'HLW2023', 'Integration'})
        function testStage1StartingScaleUsesThreeISCoefficients(testCase)
            folder = fullfile(fileparts(mfilename("fullpath")),"fixtures");
            fixture = jsondecode(fileread(fullfile(folder,"covid-initialization.json")));
            cases = fixture.cases;
            reference = cases(strcmp({cases.model},"HLW2023") & ...
                [cases.stage]==1 & strcmp({cases.scenario},"estimated-current"));
            options = testCase.Result.options;
            options.SampleEnd = datetime(reference.sample_end, InputFormat="yyyy-MM-dd");
            result = rstar("HLW2023", options).estimate(testCase.Input);
            initialParameters = result.stage1.initialParameters;
            testCase.verifyEqual(initialParameters(6), reference.is_scale, AbsTol=1e-6);
            testCase.verifyEqual(initialParameters(1:9), reference.initial_parameters, AbsTol=5e-4);
        end

        function testInitialStatesUseSelectedPresampleRows(testCase)
            trend = hpfilter(testCase.Input.("gdp.log"), Smoothing=36000);
            growth = diff(trend);
            potential = 100 * trend(4:-1:2);
            growthState = 100 * growth(3:-1:1);

            testCase.verifyEqual(testCase.Result.stage1.initialState, potential);
            testCase.verifyEqual(testCase.Result.stage2.stage2InitialState, [potential; growthState]);
            testCase.verifyEqual(testCase.Result.stage3.stage3InitialState, ...
                [potential; growthState; zeros(3,1)]);
        end

        function testAllStagesRespectStartingParameterBounds(testCase)
            options = testCase.Result.options;
            phillipsSlopeIndices = [4, 7, 5];
            for stageNumber = 1:3
                stage = testCase.Result.("stage" + stageNumber);
                testCase.verifyGreaterThanOrEqual( ...
                    stage.initialParameters(phillipsSlopeIndices(stageNumber)), ...
                    options.PhillipsCurveLowerBound);
                if stageNumber > 1
                    testCase.verifyLessThanOrEqual(stage.initialParameters(3), options.ISCurveUpperBound);
                end
            end
        end
        function testHLWMatchesPublishedFilteredSeriesAndParameters(testCase)
            actual = [testCase.Result.stage3.trendFiltered, ...
                testCase.Result.stage3.zFiltered, testCase.Result.stage3.rstarFiltered, ...
                testCase.Result.stage3.outputGapFiltered];
            expected = testCase.PublishedData{:, [3, 7, 11, 15]};
            publishedParameters = testCase.PublishedParameters{:, 2};
            expectedTheta = [publishedParameters(4:8); publishedParameters(16:18); ...
                publishedParameters(10); publishedParameters(9); publishedParameters(11:13)];
            actualTheta = testCase.Result.stage3.theta(1:13);
            testCase.verifyEqual(testCase.Input.Properties.RowTimes(5:end), testCase.PublishedData.Var1);
            testCase.verifyEqual(actual, expected, AbsTol=5e-4);
            testCase.verifyEqual(testCase.Result.lambdaG, publishedParameters(1), AbsTol=5e-4);
            testCase.verifyEqual(testCase.Result.lambdaZ, publishedParameters(2), AbsTol=5e-4);
            testCase.verifyEqual(abs(actualTheta(6:8)), abs(expectedTheta(6:8)), AbsTol=5e-4);
            testCase.verifyEqual(actualTheta([1:5, 9:13]), expectedTheta([1:5, 9:13]), AbsTol=5e-4);
        end
    end
end
