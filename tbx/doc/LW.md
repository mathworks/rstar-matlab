# Laubach-Williams (LW)

`LW` implements the original Laubach-Williams natural-rate estimator.

## Input data

Pass a timetable containing these variables:

* `gdp.log`
* `inflation`
* `inflation.expectations`
* `oil.price.inflation`
* `import.price.inflation`
* `interest`

The input must include at least eight presample quarters and nine estimation
quarters.

## Original-model example through 2019Q2

The current New York Fed LW workbook supplies all required variables. This
original-model example uses a pre-pandemic endpoint, as in the benchmarked
original-R sample, not the published COVID-adjusted current estimates. A current
data vintage can still revise observations before that endpoint.

```matlab
dataUrl = "https://www.newyorkfed.org/medialibrary/media/research/economists/williams/data/Laubach_Williams_current_estimates.xlsx";
data = readtimetable(dataUrl, Sheet="input data", RowTimes="Date", ...
    VariableNamingRule="preserve");
data = data(data.Properties.RowTimes<=datetime(2019,4,1),:);

results = rstar("LW", rstarOptions("LW")).estimate(data);
dates = data.Properties.RowTimes(9:end);

figure(Color="white",WindowStyle="normal")
hold on
plot(dates, results.stage3.rstarFiltered, LineWidth=2, DisplayName="Natural rate")
plot(dates, results.stage3.trendFiltered, LineWidth=2, DisplayName="Trend growth")
title("U.S. Laubach-Williams estimates")
xlabel("Quarter")
ylabel("Percent")
xlim([datetime(1985,1,1), dates(end)])
ylim([0, 4])
grid on
box on
legend(Location="southwest")
```

`results.stage3` contains `rstarFiltered`, `rstarSmoothed`,
`trendFiltered`, `trendSmoothed`, `zFiltered`, and `zSmoothed`.

## Initialization and constraints

Original LW uses parameter-dependent GLS initialization from the first four
observations in stage 1 and the first five in stage 2. Stage 3 uses the
reference piecewise-trend mean and a preliminary fit to obtain its first
forecast covariance; an unidentifiable GLS design selects the trend fallback.
The rank guard prevents numerical roundoff from entering the reference's
invalid seven-state GLS covariance branch.

Stage 1 represents deterministic growth in actual potential-output levels.
Its reported state arrays contain the three physical states, without the
internal constant used to represent drift. `initialState` and
`initialCovariance` are the effective physical initial moments at the fitted
parameters.

`PhillipsCurveLowerBound` applies to stages 2 and 3; stage 1 is unconstrained,
as in the original R driver. `optimization.final` is available for every
stage. Only stage 3 has `optimization.preliminary` and
`optimization.preliminaryParameters`; `optimization.initialization` records
`"gls"` or `"trend-fallback"`. LW2023 retains its separate HP/two-pass
initialization procedure.

## Reference

Laubach, T., and J. C. Williams (2003). "Measuring the Natural Rate of
Interest." *Review of Economics and Statistics*, 85(4), 1063-1070.

---

Copyright 2026 The MathWorks, Inc.
