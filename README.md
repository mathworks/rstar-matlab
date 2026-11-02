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

<div align="center">
  <img src="media/HLW2023current.png" alt="Illustrative U.S. HLW2023 natural-rate estimates" width="50%">
  <br>
  <img src="media/HLW2023current-caption.svg" alt="Static illustration of U.S. HLW2023 estimates, not a live data feed. Project benchmarks use inputs ending 2026Q2." width="50%">
</div>

## Requirements

- MATLAB R2026b (the tested and packaged release; earlier runtimes are not validated).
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


1. **Download** the [latest release](https://github.com/ebenetce/RstarMatlab/releases/latest/download/Rstar.mltbx), or pick an older version from the [releases page](https://github.com/ebenetce/RstarMatlab/releases).

2. **Install** the toolbox by double-clicking `Rstar.mltbx`, or from the MATLAB command window (with the file in your current folder):

   - **R2026b and later:**

    ```matlab
    mpminstall("Rstar.mltbx", Prompt = false)
    ```

   Earlier releases are not supported by this package; source compatibility
   would need separate validation.

## Quick start

```matlab
url = "https://www.newyorkfed.org/medialibrary/media/research/" + ...
    "economists/williams/data/Holston_Laubach_Williams_current_estimates.xlsx";
data = readtable(url, Sheet="US input data", ...
    VariableNamingRule="preserve", TextType="string");
results = rstar("HLW2023",rstarOptions("HLW2023",Verbose=false)).estimate(data);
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
Source builds also require the DocMaker dependency declared in `matlab.toml`.
Configure DocMaker's converter credentials separately; no token belongs in this repository.
For development, use [model-scoped test tasks](tests/README.md) to avoid unrelated fits.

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
