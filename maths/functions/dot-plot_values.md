<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior projections for parameter plots

Prepares distributions for posterior plots and diagnostic traces.

| | |
| --- | --- |
| Function | `.plot_values()` in [R/plot-selectors.R](../../R/plot-selectors.R) |
| Refers to | [`.random_display()`](dot-random_display.md) |
| Referred to by | none |
| Name also occurs in | `.density_values()`, `.diagnostic_values()`, `.model_panel()`, `.random_draw_events()` |

## Model and estimand of displayed coefficients

Given aligned draws $`(M_d,\theta_d)`$, the target is the posterior
of a reported coefficient, scale, random quantity or bias parameter.
A linear contrast is $`L\theta_d`$. The names of an SD are $`t_d`$ at the
fitted origin. On an original scale regression
basis `exp(intercept)` is $`t_d\exp(c_d)`$ for induced shift $`c_d`$.

## Derivation

1. Use the location display or pass the fitted model result, coefficient
   map and gate to `BayesTools::bt_project()`. Intersect the returned
   inclusion event with additional target restrictions.
2. For scale intercepts replace linear values by the reported SD from
   `.scale_display()` or the component display. Square it for variance.
   For a log intercept use $`\log t_d+c_d`$ only on positive rows.
   A continuous shift spreads a positive fixed root over a continuum.
   A fixed zero stays zero, but the shared-root linear projection can
   lose its atom flag when the shift is continuous.
3. For bias coordinates take `.bias_blocks()` and the branch support
   from `.bias_support()`. Point branches contribute atoms. The bounds
   of the continuous part span its connected intervals. Conditional
   inclusion selects the corresponding mechanism.
4. Derived random coordinates use [`.random_display()`](dot-random_display.md). Return the
   masks with the samples for later density or trace preparation.

## What must not change

A bias mechanism event differs from a nonzero coefficient. Preserve
joint posterior order and avoid smoothing point masses.

## Decisions

* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-plots.R`
* `tests/testthat/test-draws.R`
* `tests/testthat/test-plotting-core-migration.R`
