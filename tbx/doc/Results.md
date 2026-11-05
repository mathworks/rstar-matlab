# Results and supported samples

## Aligned public tables

`result.series` is the final-stage table. Each `result.stageN.series` is aligned
to that stage's estimation sample. `Date` comes from the supplied quarterly
input, or is `NaT` for undated original-model input. `VariableUnits` records:

| Fields | Units |
| --- | --- |
| `potentialFiltered`, `potentialSmoothed` | log GDP |
| `outputGapFiltered`, `outputGapSmoothed` | `100*log GDP` gap units |
| `trendFiltered`, `trendSmoothed` | annualized percentage points (`4*g`) |
| `rstarFiltered`, `rstarSmoothed`, `zFiltered`, `zSmoothed` | annualized percentage points |

Trend fields exist in stages 2/3; natural-rate and z fields exist in stage 3.
A `100*log` gap is an approximate percentage gap, not an exact proportional
percentage. Potential series are not exponentiated.

Stages also contain `dates`, `stateEstimates.filtered/smoothed`, `stateNames`,
`stateUnits`, `parameterNames`, `initialMean`, and `initialCovariance`.
`initialMean` uses physical coordinates; legacy HLW stage-1 detrended seeds
are translated for this alias only. Appended kappas are named by parameter
order (`kappa1`, etc.); their schedules map periods to vector indices.

## Legacy fields remain unchanged

Stage 2's legacy `potentialSmoothed` includes two additional lag periods
and uses `100*log GDP`, unlike `potentialFiltered` in log units. Its smoothed
gap has those extra periods too. Original HLW uses `States` in stages 1/2
and `states` in stage 3; newer models use matrix fields. The new tables are
the consistent plotting/joining interface. Legacy `xi0`/`Cov0` and
`stage2InitialState`/`stage3InitialState` are retained.

## Samples and identification

COVID models require sorted, complete calendar-quarter starts and at least
nine estimation quarters, plus eight presample quarters for LW or four for HLW.
Requested bounds remain in `model.Options`; effective bounds are in
`model.EstimationOptions` and `result.options`. Automatic bounds resolve anew.
Measurement columns must be finite, real and numeric.

LW's trend knots stay at 1973Q4 and 1995Q2 when dates are supplied. Only knots
strictly inside the trend sample enter initialization. Undated original-LW
input retains the reference alignment (gap sample beginning 1960Q1); supply
dates for shifted samples. This timing policy does not establish scientific
validity for every short or shifted research sample.

Kappa intervals are inclusive and nonoverlapping, with unique names and
positive, ordered bounds. Entirely inactive kappas are not appended. If all
relevant COVID indicator values/lags are zero, free phi is fixed to zero in
the effective settings only. IS slope bounds must be strictly negative because
z's shock scaling divides by the slope.

Wald regressions require full-rank designs, positive residual variance and
positive reference degrees of freedom. A constant growth predictor, for
example with a zero growth signal ratio, can be redundant with the intercept;
such regressions fail clearly rather than silently changing the statistic.
The inherited weighted denominator `sum(weights)-p` is preserved, so rescaling
precision weights can change the statistic.

## Convergence and uncertainty

Nonpositive optimization exit flags fail estimation before states are accepted.
Successful `optimization.final` and preliminary passes include `ExitFlag`,
`Successful`, and the requested optimizer `Options`. User output callbacks
are passed directly to MATLAB; this toolbox does not collect per-iteration
diagnostics. A step-size stop is not proof of identification or a global
optimum. A failed update leaves the last successful model result intact.

Filtered uses observations through each quarter in the supplied vintage;
revisions and full-sample parameter estimation mean it is not necessarily a
historical real-time estimate. Smoothed additionally uses later data.
The toolbox returns point estimates without the deferred NY Fed Monte Carlo
uncertainty procedure or public custom initial-moment overrides.

---

Copyright 2026 The MathWorks, Inc.
