% Copyright 2026 The MathWorks, Inc.
classdef InitialCovidISTest < matlab.unittest.TestCase
    %InitialCovidISTest Check starting fits against captured official R drivers.
    properties
        Fixture
        LWInput
        HLWInput
    end
    methods (TestClassSetup)
        function loadSourceEvidence(testCase)
            folder = fullfile(fileparts(mfilename("fullpath")), "fixtures");
            testCase.Fixture = jsondecode(fileread(fullfile(folder,"covid-initialization.json")));
            lwi = readtimetable('https://www.newyorkfed.org/medialibrary/media/research/economists/williams/data/Laubach_Williams_current_estimates.xlsx', ...
                'Sheet','input data', VariableNamingRule = 'preserve');
            lwi( lwi.Date > datetime(2026,4,1) , :) = [];
            testCase.LWInput = lwi;

            hlwi = readtimetable('https://www.newyorkfed.org/medialibrary/media/research/economists/williams/data/Holston_Laubach_Williams_current_estimates.xlsx', ...
                'Sheet','US input data', VariableNamingRule = 'preserve');
            hlwi( hlwi.date > datetime(2026,4,1) , :) = [];
            
            testCase.HLWInput = hlwi;
        end
    end
    methods (Test, TestTags = {'LW2023', 'Initialization', 'Unit'})
        function testLWInitialFitsMatchSourceBranches(testCase)
            verifyBranches(testCase,"LW2023");
        end
    end
    methods (Test, TestTags = {'HLW2023', 'Initialization', 'Unit'})
        function testHLWInitialFitsMatchSourceBranches(testCase)
            verifyBranches(testCase,"HLW2023");
        end
    end
    methods (Test, TestTags = {'HLW', 'Initialization', 'Unit'})
        function testOriginalHLWGrowthTimingMatchesR(testCase)
            cases = testCase.Fixture.cases;
            reference = cases(strcmp({cases.model},"HLW"));
            trend = hpfilter(testCase.HLWInput.("gdp.log"),Smoothing=36000);
            expected = [100*trend(4:-1:2);100*(trend(4)-trend(3))];
            testCase.verifyEqual(expected,reference.initial_state,AbsTol=1e-7);
        end
    end
end

function verifyBranches(testCase, modelName)
cases = testCase.Fixture.cases;
cases = cases(strcmp({cases.model},modelName));
maximumCoefficientError = 0;
maximumResidualError = 0;
maximumReplayError = 0;
maximumScaleError = 0;
for reference = cases'
    if modelName == "LW2023"
        data = testCase.LWInput;
        dates = data.Date;
        presample = 8;
    else
        data = testCase.HLWInput;
        dates = data.date;
        presample = 4;
    end
    data = data(dates<=datetime(reference.sample_end,InputFormat="yyyy-MM-dd"),:);
    y = data.("gdp.log");
    if modelName == "LW2023"
        y = y(5:end);
    end
    t = (1:numel(y))';
    if modelName == "LW2023"
        design = [ones(numel(y),1),t,max(t-56,0),max(t-142,0)];
    else
        design = [ones(numel(y),1),t];
    end
    gap = 100*(y-design*(design\y));
    options = rstarOptions(modelName,UseKappa=false, ...
        SampleEnd=datetime(reference.sample_end,InputFormat="yyyy-MM-dd"));
    if ~isempty(reference.fixed_phi)
        options.EstimatePhi = false;
        options.FixedPhi = reference.fixed_phi;
    end
    rate = [];
    if reference.stage>1
        rate = data.interest-data.("inflation.expectations");
    end
    [parameters,residuals] = rstar.internal.initialCovidIS(gap,rate,data.("covid.ind"),options,presample);
    diagnostic = sprintf('%s stage %d %s',modelName,reference.stage,reference.scenario);
    tolerance = 1e-8;
    estimatedPhi = strcmp(reference.scenario,"estimated-current");
    if estimatedPhi
        % R nls and MATLAB lsqnonlin have different stopping criteria.
        tolerance = 5e-4;
    end
    testCase.verifyEqual(parameters,reference.is_parameters,diagnostic,AbsTol=tolerance);
    % Compare equations at identical coefficients independently of solver
    % stopping points. The matrix oracle is separate from the production NLS.
    oracleAtR = referenceResiduals(gap,rate,data.("covid.ind"),presample, ...
        reference.is_parameters,estimatedPhi);
    oracleAtMatlab = referenceResiduals(gap,rate,data.("covid.ind"),presample, ...
        parameters,estimatedPhi);
    testCase.verifyEqual(oracleAtR,reference.is_residuals,diagnostic,AbsTol=1e-9);
    testCase.verifyEqual(residuals,oracleAtMatlab,diagnostic,AbsTol=1e-12);
    if estimatedPhi
        % Exact triangle-inequality bound for the bilinear a1*phi/a2*phi
        % terms. A coefficient tolerance is NOT a uniform residual tolerance.
        d = data.("covid.ind");
        d0 = d(presample+1:end);
        d1 = d(presample:end-1);
        d2 = d(presample-1:end-2);
        p = reference.is_parameters;
        amplification = abs(d0)+abs(gap(4:end-1)-p(end)*d1)+ ...
            abs(gap(3:end-2)-p(end)*d2)+ ...
            (abs(p(1))+tolerance)*abs(d1)+(abs(p(2))+tolerance)*abs(d2);
        if ~isempty(rate)
            amplification = amplification+abs((rate(presample:end-1)+rate(presample-1:end-2))/2)+1;
        end
        testCase.verifyLessThanOrEqual(abs(residuals-reference.is_residuals), ...
            tolerance*amplification+1e-9,diagnostic);
    else
        % OLS coefficients are directly comparable; fixed nonzero phi must
        % leave the reference's pre-insertion residuals unchanged.
        testCase.verifyEqual(residuals,reference.is_residuals,diagnostic,AbsTol=1e-8);
    end
    scale = sqrt(sum(residuals.^2)/(numel(residuals)-numel(parameters)));
    testCase.verifyEqual(scale,reference.is_scale,diagnostic,AbsTol=1e-6);
    testCase.verifyEqual(numel(parameters),3+2*(reference.stage>1),diagnostic);
    maximumCoefficientError = max(maximumCoefficientError,max(abs(parameters-reference.is_parameters)));
    maximumResidualError = max(maximumResidualError,max(abs(residuals-reference.is_residuals)));
    maximumReplayError = max(maximumReplayError,max(abs(oracleAtR-reference.is_residuals)));
    maximumScaleError = max(maximumScaleError,abs(scale-reference.is_scale));
end
fprintf('%s: coefficient error %.12g, separate-fit residual error %.12g, R replay error %.12g, scale error %.12g\n', ...
    modelName,maximumCoefficientError,maximumResidualError,maximumReplayError,maximumScaleError);
end

function residuals = referenceResiduals(gap, rate, indicator, presample, parameters, estimatedPhi)
phi = 0;
if estimatedPhi
    phi = parameters(end);
end
adjustedResponse = gap(5:end)-phi*indicator(presample+1:end);
laggedGap = [gap(4:end-1)-phi*indicator(presample:end-1), ...
    gap(3:end-2)-phi*indicator(presample-1:end-2)];
if isempty(rate)
    design = laggedGap;
else
    design = [laggedGap,(rate(presample:end-1)+rate(presample-1:end-2))/2,ones(numel(adjustedResponse),1)];
end
residuals = adjustedResponse-design*parameters(1:end-1);
end
