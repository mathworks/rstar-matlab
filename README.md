# Rstar: Natural Rate of Interest Estimation in MATLAB

[![Rstar CI](https://github.com/ebenetce/RstarMatlab/actions/workflows/test.yml/badge.svg)](https://ebenetce.github.io/RstarMatlab/results.html)
[![coverage](https://img.shields.io/badge/dynamic/xml?url=https://ebenetce.github.io/RstarMatlab/coverage.xml&query=round%28//coverage/@line-rate%2A100%29&suffix=%25&label=coverage)](https://ebenetce.github.io/RstarMatlab/coverage.html)

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=ebenetce/RstarMatlab&project=matlab.toml&file=tbx/doc/mfiles/GettingStarted.m)

Rstar is a MATLAB&reg; toolbox for estimating the natural rate of interest using
the Laubach-Williams (LW) and Holston-Laubach-Williams (HLW) models, including
their COVID-adjusted 2023 specifications.

The toolbox is an independent MATLAB&reg; implementation. Current and real-time
published inputs and estimates are provided by the
[Federal Reserve Bank of New York](https://www.newyorkfed.org/research/policy/rstar).

Rstar turns the multi-stage LW and HLW estimation procedure into a tested, reusable MATLAB workflow: supply a quarterly table, choose a published specification, and obtain filtered estimates and diagnostics. It is useful when you need to reproduce a vintage, update the estimates with new data, or apply the models consistently without maintaining a bespoke collection of estimation scripts.

<figure>
  <img 
    src="media/HLW2023current.png" 
    alt="Current HLW2023 estimates" 
    style="width: 50%; display: block; margin: auto;">

  <figcaption style="width: 50%; margin: auto;"> Current U.S. natural-rate estimate from the COVID-adjusted Holston–Laubach–Williams (HLW2023) model, using the current New York Fed input vintage.
  </figcaption>
</figure>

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


1. **Download** the [latest release](https://github.com/mathworks/RstarMatlab/releases/latest/download/Rstar.mltbx), or pick an older version from the [releases page](https://github.com/mathworks/RstarMatlab/releases).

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

```matlab
url = "https://www.newyorkfed.org/medialibrary/media/research/economists/williams/data/Holston_Laubach_Williams_current_estimates.xlsx";
data = readtable(url, Sheet="US input data", ...
    VariableNamingRule="preserve", TextType="string");

results = rstar("HLW2023",rstarOptions("HLW2023")).estimate(data);

plot(results.series.Date,results.series.rstarFiltered,LineWidth=2)
ylabel("Annualized percentage points")
grid on
```

See [GettingStarted.m](tbx/doc/mfiles/GettingStarted.m) for complete U.S.,
Canada, and euro-area examples.

## Models

| Model | Description |
| --- | --- |
| `LW` | Original Laubach-Williams model |
| `HLW` | Original Holston-Laubach-Williams model |
| `LW2023` | COVID-adjusted Laubach-Williams model |
| `HLW2023` | COVID-adjusted Holston-Laubach-Williams model |

Create a model with `rstar(modelName, options)` and configuration with
`rstarOptions(modelName)`.

## Test and package

Tests download the current NY Fed workbooks into a temporary cache on first
use.

```matlab
buildtool test
buildtool package
```

`buildtool package` runs code checks, tests, documentation generation, and
creates `release/Rstar.mltbx`.

Before a local package build, set its version with `setenv("RSTAR","v1.2.3")`.
For development, run the following tasks from the MATLAB command window in
the project folder. `buildtool` opens the project and configures its paths
automatically; no manual `addpath` is needed.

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
buildtool testShared testHLW2023 check
```

Tests use two kinds of reference data:

- Current-vintage integration tests use NY Fed workbooks cached in
  `fullfile(tempdir,"rstar-test-data")`. Network access is needed when the
  workbooks are absent; cached files are not automatically refreshed.
- Frozen regression evidence in `tests/fixtures` includes original-LW
  states, likelihoods, and initialization/covariance checks, plus captured
  COVID-adjusted R starting fits. These fixtures do not require a running
  R container. Updating the workbook cache changes the tested vintage;
  frozen fixtures should only be regenerated deliberately from verified
  reference runs, not to accommodate failing assertions.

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

## References

- Laubach, T., and J. C. Williams (2003), “Measuring the Natural Rate of
  Interest,” *Review of Economics and Statistics*, 85(4), 1063–1070.
- Holston, K., T. Laubach, and J. C. Williams (2017), “Measuring the Natural
  Rate of Interest: International Trends and Determinants,” *Journal of
  International Economics*, 108(S1), S59–S75.
- Holston, K., T. Laubach, and J. C. Williams (2023), “Measuring the Natural
  Rate of Interest after COVID-19,” *Federal Reserve Bank of New York Staff
  Reports*, no. 1063.
