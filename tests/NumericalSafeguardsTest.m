% Copyright 2026 The MathWorks, Inc.
classdef NumericalSafeguardsTest < matlab.unittest.TestCase
    methods (Test,TestTags={'Shared','Unit'})
        function testLwTrendKnotsStayAtHistoricalQuarters(testCase)
            dates = datetime(1959,1,1)+calquarters((0:199)');
            y = 5+.01*(1:200)'+.02*sin((1:200)');
            data = timetable(y,RowTimes=dates,VariableNames="gdp.log");
            [~,~,knots] = rstar.internal.lwInitialTrend(y,data);
            testCase.verifyEqual(knots,[56,142]);
            [~,~,shifted] = rstar.internal.lwInitialTrend(y(21:end),data(21:end,:));
            testCase.verifyEqual(shifted,[36,122]);
            short = data(end-20:end,:);
            [trend,coefficients,knots] = rstar.internal.lwInitialTrend(short.("gdp.log"),short);
            testCase.verifyEmpty(knots);
            testCase.verifySize(coefficients,[2,1]);
            testCase.verifySize(trend,[17,1]);
        end
        function testUserStoppingCallbackIsPreserved(testCase)
            options = rstar.utils.maximumLikelihoodOptions( ...
                OutputFcn=@(~,~,state) strcmp(state,'init'));
            testCase.verifyError(@() rstar.internal.fitParameters(ssm(@scalarMap), ...
                [1;1.2;.9;1.1],.5,.05,2,options),"rstar:estimation:UnsuccessfulOptimization");
        end
        function testOlsRejectsInvalidRegressions(testCase)
            testCase.verifyError(@() rstar.utils.ols(ones(4,2),(1:4)'),"rstar:utils:ols:RankDeficient");
            testCase.verifyError(@() rstar.utils.ols(eye(3),(1:3)'), ...
                "rstar:utils:ols:InsufficientDegreesOfFreedom");
            testCase.verifyError(@() requestOlsScale([ones(4,1),(1:4)'],(1:4)'), ...
                "rstar:utils:ols:ZeroResidualVariance");
        end
        function testWaldMatchesIndependentReferenceFormula(testCase)
            y = [0;1;0;1;2;3;2;3];
            [~,statistic] = rstar.utils.expwaldstat(y,ones(8,1));
            testCase.verifyEqual(statistic,12,AbsTol=1e-11);
            weights = [1;2;1;2;1;2;1;2];
            y = [0;1;0;1;1;2;1;2];
            design = [ones(8,1),[zeros(4,1);ones(4,1)]];
            normal = design'*(weights.*design);
            coefficients = normal\(design'*(weights.*y));
            variance = sum(weights.*(y-design*coefficients).^2)/(sum(weights)-2);
            inverse = normal\eye(2);
            expected = coefficients(2)^2/(2*variance*inverse(2,2));
            [~,actual] = rstar.utils.expwaldstat(y,ones(8,1),Weights=weights);
            testCase.verifyEqual(actual,expected,AbsTol=1e-11);
        end
        function testWaldRejectsUndefinedStatistics(testCase)
            y = [0;1;0;1;2;3;2;3];
            testCase.verifyError(@() rstar.utils.expwaldstat(y,ones(8,1),Weights=.1*ones(8,1)), ...
                "rstar:utils:expwaldstat:InsufficientDegreesOfFreedom");
            testCase.verifyError(@() rstar.utils.expwaldstat(y,ones(8,2)), ...
                "rstar:utils:expwaldstat:RankDeficient");
            testCase.verifyError(@() rstar.utils.expwaldstat([zeros(4,1);ones(4,1)],ones(8,1)), ...
                "rstar:utils:expwaldstat:ZeroResidualVariance");
            testCase.verifyError(@() rstar.utils.expwaldstat(y+[zeros(4,1);100*ones(4,1)],ones(8,1)), ...
                "rstar:utils:expwaldstat:OutOfRange");
        end
        function testKappaSchedulesAreIdentifiedAndValidated(testCase)
            inputs = rstar.CovidAdjustedOptions.defaultKappaInputs();
            [p,~,~,s] = rstar.utils.appendKappaParameters(2,-Inf,Inf,20, ...
                KappaInputs=inputs,SampleStart=datetime(2000,1,1),UseKappa=true);
            testCase.verifyEqual(p,2);
            testCase.verifyEqual(s,zeros(20,1));
            inputs.EndDate(1) = inputs.StartDate(2);
            testCase.verifyError(@() append(inputs), ...
                "rstar:utils:appendKappaParameters:OverlappingKappaIntervals");
            inputs = rstar.CovidAdjustedOptions.defaultKappaInputs();
            inputs.InitialValue(1) = 0;
            testCase.verifyError(@() append(inputs),"rstar:utils:appendKappaParameters:InvalidKappaBounds");
        end
        function testInactivePhiIsFixedOnlyInResolvedOptions(testCase)
            count = 24;
            data = timetable(zeros(count,1), ...
                RowTimes=datetime(2000,1,1)+calquarters((0:count-1)'), ...
                VariableNames="covid.ind");
            requested = rstar.LW2023Options();
            [~,effective] = rstar.utils.prepareQuarterlyData(data,requested,8);
            testCase.verifyTrue(requested.EstimatePhi);
            testCase.verifyFalse(effective.EstimatePhi);
            testCase.verifyEqual(effective.FixedPhi,0);
            testCase.verifyError(@() rstar.LWOptions(ISCurveUpperBound=0),"MATLAB:validators:mustBeNegative");
        end
        function testHlwFactorIncludesZeroBoundary(testCase)
            for scale = [0,.5,2]
                B = rstar.internal.hlwStage3InnovationFactor(.1,.2,scale,.8,-.3);
                Q = zeros(7);
                Q(1,1) = (1+.1^2)*scale^2;
                Q(1,4) = .1^2*scale^2;
                Q(4,1) = Q(1,4);
                Q(4,4) = .1^2*scale^2;
                Q(6,6) = (.2*.8/-.3)^2;
                testCase.verifyEqual(B*B',Q,AbsTol=1e-14);
                testCase.verifyTrue(all(isfinite(B),"all"));
            end
        end
        function testFailedOptimizationIsRejected(testCase)
            model = ssm(@scalarMap);
            options = rstar.utils.maximumLikelihoodOptions(MaxIterations=1,MaxFunctionEvaluations=1);
            testCase.verifyError(@() rstar.internal.fitParameters(model,[1;1.2;.9;1.1],.5,.05,2,options), ...
                "rstar:estimation:UnsuccessfulOptimization");
        end
        function testSuccessfulOptimizationRetainsNativeOutput(testCase)
            model = ssm(@scalarMap);
            options = rstar.utils.maximumLikelihoodOptions(OutputFcn=@(~,~,~) false);
            observations = [1;1.2;.9;1.1];
            [~,parameters,likelihood,output] = rstar.internal.fitParameters( ...
                model,observations,.5,.05,2,options);
            [~,nativeParameters,~,nativeLikelihood,nativeOutput] = estimate( ...
                model,observations,.5,Options=options,lb=.05,ub=2,Display="off");
            testCase.verifyTrue(output.Successful);
            testCase.verifyEqual(output.ExitFlag, nativeOutput.ExitFlag);
            testCase.verifyEqual(output.Options, options);
            testCase.verifyEqual(parameters, nativeParameters);
            testCase.verifyEqual(likelihood, nativeLikelihood);
            testCase.verifyFalse(isfield(output,"Diagnostics"));
        end
        function testUserStoppingCallbackListIsPreserved(testCase)
            callbacks = {@(~,~,~) false, @(~,~,state) strcmp(state,'init')};
            options = rstar.utils.maximumLikelihoodOptions(OutputFcn=callbacks);
            testCase.verifyError(@() rstar.internal.fitParameters(ssm(@scalarMap), ...
                [1;1.2;.9;1.1],.5,.05,2,options),"rstar:estimation:UnsuccessfulOptimization");
            testCase.verifyEqual(options.OutputFcn, callbacks);
        end
    end
end
function requestOlsScale(x,y)
[~,~,~] = rstar.utils.ols(x,y);
end
function append(inputs)
rstar.utils.appendKappaParameters(2,-Inf,Inf,20,KappaInputs=inputs, ...
    SampleStart=datetime(2020,1,1),UseKappa=true);
end
function [A,B,C,D,Mean0,Cov0,StateType] = scalarMap(parameter)
A = .8;
B = .1;
C = 1;
D = parameter;
Mean0 = 0;
Cov0 = 1;
StateType = 0;
end
