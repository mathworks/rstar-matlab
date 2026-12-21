# Rstar: Natural Rate of Interest Estimation

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=mathworks/rstar-matlab&project=matlab.toml&file=tbx/doc/mfiles/GettingStarted.m)
[![Rstar CI](https://github.com/mathworks/rstar-matlab/actions/workflows/test.yml/badge.svg)](https://mathworks.github.io/rstar-matlab/results.html)
[![coverage](https://img.shields.io/badge/dynamic/xml?url=https://mathworks.github.io/rstar-matlab/coverage.xml&query=round%28//coverage/@line-rate%2A100%29&suffix=%25&label=coverage)](https://mathworks.github.io/rstar-matlab/coverage.html)

Rstar is a MATLAB&reg; toolbox for estimating the natural rate of interest using
the Laubach-Williams (LW) and Holston-Laubach-Williams (HLW) models, including
their COVID-adjusted 2023 specifications.

The toolbox is an independent MATLAB&reg; implementation. Current and real-time
published inputs and estimates are provided by the
[Federal Reserve Bank of New York](https://www.newyorkfed.org/research/policy/rstar).

Rstar turns the multi-stage LW and HLW estimation procedure into a tested, reusable MATLAB workflow: supply a quarterly timetable, choose a published specification, and obtain filtered estimates and diagnostics. It is useful when you need to reproduce a vintage, update the estimates with new data, or apply the models consistently without maintaining a bespoke collection of estimation scripts.

## Requirements

- MATLAB R2024a or newer
- Econometrics Toolbox&trade;
- Optimization Toolbox&trade;
- Statistics and Machine Learning Toolbox&trade;
- (Optional) Parallel Computing Toolbox&trade;
- (Optional) Datafeed Toolbox&trade;

The optional input-recreation example also requires a FRED&reg; API key stored in the MATLAB&reg; vault:

```matlab
setSecret("FREDKEY", "your-fred-api-key")
```

## Install


1. **Download** the [latest release](https://github.com/mathworks/rstar-matlab/releases/latest/download/Rstar.mltbx), or pick an older version from the [releases page](https://github.com/mathworks/rstar-matlab/releases).

2. **Install** the toolbox by double-clicking `Rstar.mltbx`, or from the MATLAB command window (with the file in your current folder):

   - **R2026b and later:**

    ```matlab
    mpminstall("Rstar.mltbx", Prompt = false)
    ```

   - **Earlier releases:**

    ```matlab
    matlab.addons.install("Rstar.mltbx")
    ```

## Quick start

To replicate the current U.S. natural-rate estimate from the COVID-adjusted Holston–Laubach–Williams (HLW2023) model, using the current New York Fed input vintage one can simply read the input data.

```matlab
url = "https://www.newyorkfed.org/medialibrary/media/research/economists/williams/data/Holston_Laubach_Williams_current_estimates.xlsx";
data = readtimetable(url, Sheet="US input data", RowTimes="date", ...
    VariableNamingRule="preserve");
```

Create and estimate a HLW2023 model

```matlab
results = rstar("HLW2023").estimate(data);
```

and plot the results

```matlab
dates = data.Properties.RowTimes(5:end);

f = figure(Color="white",WindowStyle="normal");
ax = axes(f);
hold(ax, "on")
plot(ax, dates, results.stage3.rstarFiltered, LineWidth=2, DisplayName="Natural rate")
plot(ax, dates, results.stage3.trendFiltered, LineWidth=2, DisplayName="Trend growth")
title("Current U.S. Holston-Laubach-Williams estimates")
ylabel("Percent")
xlim([datetime(1985,1,1), dates(end)])
ylim([0, 4])
grid on; box on;
legend(Location="southwest")
```

<p align="center">
  <img
    src="media/HLW2023current.png"
    alt="Current HLW2023 estimates"
    width="50%">
</p>

## Models and Documentation

| Model | Description |
| --- | --- |
| [`LW`](https://github.com/mathworks/rstar-matlab/blob/main/tbx/doc/LW.md) | Original Laubach-Williams model |
| [`HLW`](https://github.com/mathworks/rstar-matlab/blob/main/tbx/doc/HLW.md) | Original Holston-Laubach-Williams model |
| [`LW2023`](https://github.com/mathworks/rstar-matlab/blob/main/tbx/doc/LW2023.md) | COVID-adjusted Laubach-Williams model |
| [`HLW2023`](https://github.com/mathworks/rstar-matlab/blob/main/tbx/doc/HLW2023.md) | COVID-adjusted Holston-Laubach-Williams model |

Create a model with `rstar(modelName, options)` and configuration with
`rstarOptions(modelName)`. See [Documentation](tbx/doc/index.md) for a complete specification

## Results and interpretation

`results.series` and each `results.stageN.series` provide aligned dates and
consistent units. Legacy stage fields are retained; see the [results reference](tbx/doc/Results.md).
Automatic sample bounds remain automatic on model reuse; the effective bounds
are recorded in `results.options`.

The natural rate is a latent, model-dependent low-frequency estimate, not an
observable policy target. Filtered estimates use observations through each
quarter **within the supplied data vintage**; they are not historical real-time
estimates when the inputs have since been revised. Smoothed estimates also use
later observations. Identification, constraints and pandemic treatment matter.

The toolbox currently returns point estimates without the NY Fed Monte Carlo
uncertainty procedure; that feature is deferred. Initial states/covariances
are model-initialized, not freely supplied by the public API. The optional
FRED script reconstructs inputs from current observations and may differ from
the published workbook in data vintage and precision.

## Test and package

Tests download the current NY Fed workbooks into a temporary cache on first
use.

```matlab
>> buildtool test
>> buildtool package
```

`buildtool package` runs code checks, tests, documentation generation, and
creates `release/Rstar.mltbx`.

Before a local package build, set its version with `setenv("RSTAR","v1.2.3")`.

| Task | Coverage |
| --- | --- |
| `buildtool testLW` | Original LW unit and integration tests |
| `buildtool testLW2023` | COVID-adjusted LW unit and integration tests |
| `buildtool testHLW` | Original HLW unit and integration tests |
| `buildtool testHLW2023` | COVID-adjusted HLW unit and integration tests |
| `buildtool testShared` | Shared utilities, options, input validation, and workflow tests |
| `buildtool testInitialization` | Starting-fit checks against captured original R code |

Tasks select tests by their `TestTags`. A test can belong to more than one
group. Model-scoped tasks avoid unrelated model fits and do not generate
the full suite's coverage reports. Shared tests include small solver checks,
so they are not entirely estimation-free.

For example, after changing HLW2023 code:

```matlab
>> buildtool testShared testHLW2023 check
```

Tests use two kinds of reference data:

- Current-vintage integration tests use NY Fed workbooks. Network access is needed when the
  workbooks are absent; cached files are not automatically refreshed.
- Frozen regression evidence in `tests/fixtures` includes original-LW
  states, likelihoods, and initialization/covariance checks, plus captured
  COVID-adjusted starting fits.

## References

- Laubach, T., and J. C. Williams (2003), “Measuring the Natural Rate of
  Interest,” *Review of Economics and Statistics*, 85(4), 1063–1070.
- Holston, K., T. Laubach, and J. C. Williams (2017), “Measuring the Natural
  Rate of Interest: International Trends and Determinants,” *Journal of
  International Economics*, 108(S1), S59–S75.
- Holston, K., T. Laubach, and J. C. Williams (2023), “Measuring the Natural
  Rate of Interest after COVID-19,” *Federal Reserve Bank of New York Staff
  Reports*, no. 1063.
