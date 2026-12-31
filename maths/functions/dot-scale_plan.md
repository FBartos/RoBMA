<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Heterogeneity regression and prior groups

Resolve the priors that determine [`.study_scales()`](dot-study_scales.md).

| | |
| --- | --- |
| Function | `.scale_plan()` in [R/outcomes.R](../../R/outcomes.R) |
| Refers to | [`.component_scales()`](dot-component_scales.md), [`.group_priors()`](dot-group_priors.md), [`.study_scales()`](dot-study_scales.md) |
| Referred to by | [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.component_scale_plan()`, `.resolve()` |

## Model and estimand of the row SD regression

For standardized or original design row $`z_i`$ excluding the intercept,
the heterogeneity SD is $`\tau_i=\tau_0\exp(z_i^\top\alpha)`$.
For a component this gives its root SD. [`.component_scales()`](dot-component_scales.md) multiplies
it by the square root of the block's variance share.

## Derivation

1. The log-SD intercept corresponds to a baseline SD $`\tau_0`$.
   A named alternative intercept passes through `.scale_intercept()`
   as a positive SD law. Otherwise the heterogeneity declaration supplies it.
   No log-density Jacobian is needed because the prior is on the SD itself.
2. [`.group_priors()`](dot-group_priors.md) supplies slope declarations. A missing default
   alternative is $`N(0,s^2)`$ with the configured informed or unit
   information slope SD. `.rescale_law()` passes each law and `multiplier`
   to `BayesTools::bt_rescale()`.
3. Align priors and nulls by design ID and group columns by `scale:` term.
   A default averaging null fixes the slope at zero. Explicit omission
   can leave one law alone. A single-model spike supplies its own null.

## What must not change

A common scale needs an alternative with positive SD support. Outside
multivariate models a point-zero SD null is rejected for a single model
and removed with a warning under averaging. Where admitted, a zero
baseline gives zero row SDs. A zero slope gives a multiplier of one.

## Decisions

None recorded

## Checks

`tests/testthat/test-component-scale.R` and `tests/testthat/test-restored-behaviour.R`
