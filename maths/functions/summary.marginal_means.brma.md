<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal estimates, predictive limits and row hypotheses

Summarizes the settings and test stored by `marginal_means.brma()`.

| | |
| --- | --- |
| Function | `summary.marginal_means.brma()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.effect_transform()`](dot-effect_transform.md), [`.grid()`](dot-grid.md), [`.hypothesis_source()`](dot-hypothesis_source.md), [`.marginal_scale()`](dot-marginal_scale.md), [`.mixture_intervals()`](dot-mixture_intervals.md) |
| Referred to by | none |
| Name also occurs in | `[.summary.marginal_means.brma()`, `print.marginal_means.brma()`, `print.summary.marginal_means.brma()` |

## Model and estimand of a marginal summary

For one row let $`\mu_s`$ be the location from [`.grid()`](dot-grid.md) and
$`\tau_s`$ its SD from [`.marginal_scale()`](dot-marginal_scale.md) at joint draw $`s`$.
Estimates use all draws by default. For conditional estimates retain
draws including at least one contributor to this row. An always included
contributor keeps all draws.
For $`n`$ retained draws, the displayed location has empirical law
$`n^{-1}\sum_s\delta_{g(\mu_s)}`$ under display conversion $`g`$.
The fitted-scale predictive law for one new true effect is

```math
P_*=\frac{1}{n}\sum_s \mathrm N(\mu_s,\tau_s^2),\qquad \mathrm N(\mu,0)=\delta_\mu.
```

Bayes factors default on for model-averaged fits. The default row test
compares the unrestricted fitted-scale mean with $`\mu=0`$, conditional
on inclusion of the final contrast. Both estimates and tests average
over single-model spikes.

## Derivation

1. `.target()` supplies `X`. For each row `.mapped_projection()`
   gives `x_raw` and `keep`. An all-zero row gives zero on every draw.
   Convert draws with [`.effect_transform()`](dot-effect_transform.md). Pass the resulting `x`
   and `probs` to `BayesTools::bt_summary()` for the arithmetic mean,
   sample SD and R's type-7 interpolated quantiles (`CI`).
2. Pass `x_raw`, `tau_row[keep]`, `probs` and `conversion` to
   [`.mixture_intervals()`](dot-mixture_intervals.md). For interior probability $`p`$, the
   predictive limit is $`g(\inf\{y:P_*((-\infty,y])\ge p\})`$.
   At zero and one use the transformed support limits where defined.
   A missing SD (`NULL`) gives missing `PI` entries.
3. When `bf` is requested, [`.hypothesis_source()`](dot-hypothesis_source.md) binds the dot to
   the current weight row. `.run_hypothesis()` tests `test$hypothesis`
   under `test$conditional`, independently of the summary's `type`.
   For a comparison with another level, subtract that row before
   selecting the inclusion event.
4. Keep `raw_log_bf10` and the reported percentage error. Negate the
   log ratio for `BF01` and exponentiate unless `logBF` is requested.
   A fixed mean or self-comparison may have no test. Handled ordinate
   failures leave the estimates and a missing Bayes factor. Attempting
   to estimate a GLMM ordinate with IWMDE stops the summary.

## What must not change

Pair each SD with its own location. Transform draws before summarizing
and transform predictive quantiles after inversion. Test in fitted units.

## Decisions

None recorded

## Checks

`tests/testthat/test-marginal-method.R` and `tests/testthat/test-marginal-pi.R`
