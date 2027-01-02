<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Heterogeneity at the predictor origin

Builds scalar hypotheses for the scale intercept, its logarithm and its variance.

| | |
| --- | --- |
| Function | `.scale_target()` in [R/scalar-scale.R](../../R/scalar-scale.R) |
| Refers to | [`.divided_part()`](dot-divided_part.md), [`.original_record()`](dot-original_record.md), [`.total_division()`](dot-total_division.md) |
| Referred to by | [`.block_target()`](dot-block_target.md), [`.component_scale_local_target()`](dot-component_scale_local_target.md), [`.scalar_target()`](dot-scalar_target.md) |
| Name also occurs in | `.block_target()`, `.component_scale_local_target()`, `.scalar_quantity()`, `.scale_total_target()` |

## Model and estimand of the scale intercept

In a scale regression with root SD $`T`$ and fitted slope vector
$`\beta`$, the SD at design row $`z`$ is $`T\exp(z^\top\beta)`$.
The names of an SD (`tau`, `tau2`, `tau(study)`, `tau_study`) are $`T`$, or $`T^2`$.
This is the fitted origin, where continuous predictors are at their mean if the
fitting call scaled them and at zero if it did not.
The intercept `exp(intercept)` is $`Y=T\exp(w^\top\beta)`$ at the requested
origin. The log intercept is $`\log T+w^\top\beta`$ only where $`T>0`$.

## Derivation

1. For an SD name and at the fitted origin $`w=0`$. Otherwise take the slope entries in the
   first row of the map of [`.original_record()`](dot-original_record.md) as `map`, treating magnitudes below
   $`10^{-10}`$ as rounding error. For a predictor centered at $`m`$
   and divided by $`s`$, its weight is $`-m/s`$.
2. `BayesTools::bt_linear_law()` takes the model and nonzero contrast
   without conditioning on slope inclusion. `BayesTools::bt_project()`
   takes the fit and same weights to give sampled shifts and atom flags.
   Exponentiate each sampled shift for the posterior `multiplier`.
   With [`.total_division()`](dot-total_division.md) the slopes and the SD are dependent in the prior,
   and [`.divided_part()`](dot-divided_part.md) averages over both.
3. For each root gate, multiply its probability by the weights returned
   by `BayesTools::bt_components()` for the corresponding law. Match
   `selected` rows by event and mixture choice. Omit a zero SD only for
   the log target. `.scale_total_target()` sets `power` for a total variance.

## What must not change

Keep slope dependence within posterior rows. A log test excludes structural
zeros and a natural-scale test retains them. An SD name does not depend on `standardized`.

## Decisions

* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-astra-final-fixes.R` (original origin)
