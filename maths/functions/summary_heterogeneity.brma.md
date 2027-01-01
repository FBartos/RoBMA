<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Absolute and relative heterogeneity

Produces the posterior tables of `summary_heterogeneity()`.

| | |
| --- | --- |
| Function | `summary_heterogeneity.brma()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.random_measures()`](dot-random_measures.md), [`.reference_variance()`](dot-reference_variance.md) |
| Referred to by | none |
| Name also occurs in | `.heterogeneity_table()` |

## Model and estimand of heterogeneity summaries

For independent sampling with variance $`s_i^2`$ and Gaussian latent
variation $`v_i`$, relative heterogeneity uses the typical sampling
variance $`v_0`$ of [`.reference_variance()`](dot-reference_variance.md). Under scale regression use the
squared SD at the intercept of the fitted design, which is at the mean of centered
predictors. Otherwise use the relevant fitted variances.
At each posterior draw report

```math
\tau^2=\bar v,\quad \tau=\sqrt{\bar v},\quad I^2=\frac{100}{K}\sum_i\frac{v_i}{v_i+v_0},\quad H^2=1+\bar v/v_0.
```

## Derivation

1. Add independent variances for a total. The first of several tables adds
   the mean squared block scales, before the random designs apply. If the predictors
   or the known covariance matrices of the random effects give them another average
   variance over the estimates (`.design_changes_total()`), `component = "total"` of a model
   without scale predictors is this average, `tau_average`, from the row projections of `.row_scale()`.
   [`.random_measures()`](dot-random_measures.md) supplies coefficient summaries.
2. Divide each heterogeneity variance by its total with sampling
   variance for `I2`. Averaging total divided by sampling variance gives
   `H2`. A cluster share $`\rho`$ partitions variance and `I2` in
   proportions $`1-\rho`$ and $`\rho`$. Take square roots after splitting.
3. `.heterogeneity_table()` passes the columns and distinct `probs` to
   `BayesTools::bt_summary()` for means, SDs and quantiles, excluding
   undefined entries columnwise and restoring probability order.

## What must not change

Relative measures require a defined reference. A zero variance is
a real observation for SD summaries even if a share is undefined.

## Decisions

* `2026-12-29-heterogeneity-at-the-scale-intercept`
* `2026-10-25-pooled-heterogeneity-is-the-mean-sd`
* `2026-12-31-two-totals-of-heterogeneity`
* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-estimates.R`
* `tests/testthat/test-maths-prediction.R`
