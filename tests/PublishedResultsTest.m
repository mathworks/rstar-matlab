% Copyright 2026 The MathWorks, Inc.

classdef PublishedResultsTest < matlab.unittest.TestCase
    %PublishedResultsTest Compare LW2023 with the published U.S. vintage.

    properties
        LWResult
        LWInput
        LWPublishedData
        LWPublishedParameters
    end

    methods (TestClassSetup)
        function estimatePublishedVintages(testCase)
            files = setupPublishedData;

            testCase.LWInput = readtimetable(files.LW, Sheet="input data", RowTimes="Date", ...
                VariableNamingRule="preserve", TextType="string");
            testCase.LWPublishedData = readtable(files.LW, Sheet="data", ...
                VariableNamingRule="preserve", TextType="string");
            testCase.LWPublishedParameters = readtable(files.LW, ...
                Sheet="parameters", VariableNamingRule="preserve", ...
                TextType="string");
            lwOptions = rstarOptions("LW2023", Verbose=false);
            testCase.LWResult = rstar("LW2023", lwOptions).estimate(testCase.LWInput);
            testCase.verifyEqual(testCase.LWResult.options.SampleStart, ...
                testCase.LWInput.Properties.RowTimes(1) + calquarters(8));
            testCase.verifyEqual(testCase.LWResult.options.SampleEnd, ...
                testCase.LWInput.Properties.RowTimes(end));

        end
    end

    methods (Test, TestTags = {'LW2023', 'Integration'})
        function testStage1UsesLevelDriftAndReportsPhysicalStates(testCase)
            stage = testCase.LWResult.stage1;
            data = testCase.LWInput;
            p = stage.theta;
            Y = [100 * data.("gdp.log")(9:end), data.inflation(9:end)];
            X = [100 * data.("gdp.log")(8:end-1), 100 * data.("gdp.log")(7:end-2), ...
                data.inflation(8:end-1), ...
                (data.inflation(7:end-2)+data.inflation(6:end-3)+data.inflation(5:end-4))/3, ...
                (data.inflation(4:end-5)+data.inflation(3:end-6)+ ...
                data.inflation(2:end-7)+data.inflation(1:end-8))/4, ...
                data.("oil.price.inflation")(8:end-1)-data.inflation(8:end-1), ...
                data.("import.price.inflation")(9:end)-data.inflation(9:end), ...
                data.("covid.ind")(9:end), data.("covid.ind")(8:end-1), ...
                data.("covid.ind")(7:end-2)];
            regression = [p(1),p(5); p(2),0; 0,p(3); 0,p(4); 0,1-p(3)-p(4); ...
                0,p(6); 0,p(7); p(12),0; -p(1)*p(12),-p(5)*p(12); -p(2)*p(12),0];
            % Independent actual-level representation: no data detrending or
            % transformed initial mean. The constant state adds g each period.
            A = [1,0,0,p(8); 1,0,0,0; 0,1,0,0; 0,0,0,1];
            B = [diag([p(11),0,0]); zeros(1,3)];
            C = [1,-p(1),-p(2),0; 0,-p(5),0,0];
            kappa = rstar.utils.kappaValues(p, stage.kappaSchedule);
            D = arrayfun(@(value) value*diag(p(9:10)), kappa, UniformOutput=false);
            hpMean = 100 * hpfilter(data.("gdp.log")(5:end), Smoothing=36000);
            hpMean = hpMean(4:-1:2);
            testCase.verifyEqual(stage.initialState, hpMean, AbsTol=1e-10);
            model = ssm(A, B, C, D, Mean0=[hpMean;1], ...
                Cov0=blkdiag(stage.initialCovariance,0), StateType=[2,2,2,1]);
            [filtered, likelihood] = filter(model, Y-X*regression);
            smoothed = smooth(model, Y-X*regression);
            testCase.verifyEqual(stage.filteredStates, filtered(:,1:3), AbsTol=1e-8);
            testCase.verifyEqual(stage.smoothedStates, smoothed(:,1:3), AbsTol=1e-8);
            testCase.verifyEqual(stage.logLikelihood, likelihood, AbsTol=1e-8);
            testCase.verifyEqual(stage.potentialFiltered, filtered(:,1)/100, AbsTol=1e-10);
            testCase.verifyEqual(stage.potentialSmoothed, smoothed(:,1)/100, AbsTol=1e-10);
            covidAdjustment = p(12) * data.("covid.ind")(9:end);
            testCase.verifyEqual(stage.outputGapFiltered, ...
                Y(:,1)-filtered(:,1)-covidAdjustment, AbsTol=1e-8);
            testCase.verifyEqual(stage.outputGapSmoothed, ...
                Y(:,1)-smoothed(:,1)-covidAdjustment, AbsTol=1e-8);
        end

        function testLWMatchesPublishedFilteredAndSmoothedSeries(testCase)
            actual = [ ...
                testCase.LWResult.stage3.rstarFiltered, ...
                testCase.LWResult.stage3.trendFiltered, ...
                testCase.LWResult.stage3.zFiltered, ...
                testCase.LWResult.stage3.outputGapFiltered, ...
                testCase.LWResult.stage3.rstarSmoothed, ...
                testCase.LWResult.stage3.trendSmoothed, ...
                testCase.LWResult.stage3.zSmoothed, ...
                testCase.LWResult.stage3.outputGapSmoothed];
            expected = testCase.LWPublishedData{:, [3:6, 8:11]};

            testCase.verifyEqual(testCase.LWInput.Properties.RowTimes(9:end), ...
                testCase.LWPublishedData.Var1);
            testCase.verifyEqual(actual, expected, AbsTol=0.06);
        end

        function testLWMatchesPublishedParameters(testCase)
            expected = testCase.LWPublishedParameters{1, 2:end};
            actual = [ ...
                testCase.LWResult.stage3.theta(1:13)', ...
                testCase.LWResult.stage3.theta(14:16)'];

            testCase.verifyEqual(testCase.LWResult.lambdaG, ...
                testCase.LWPublishedParameters{7, 2}, AbsTol=0.003);
            testCase.verifyEqual(testCase.LWResult.lambdaZ, ...
                testCase.LWPublishedParameters{8, 2}, AbsTol=0.002);
            testCase.verifyEqual(testCase.LWResult.stage3.logLikelihood, ...
                testCase.LWPublishedParameters{6, 2}, AbsTol=0.25);
            testCase.verifyEqual(actual(1:13), expected(1:13), AbsTol=0.02);
            testCase.verifyEqual(actual(14:16), expected(14:16), AbsTol=0.06);
        end

    end
end
