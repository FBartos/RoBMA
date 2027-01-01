<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reporting the component scale intercept

Prepares the scale columns for summaries and influence diagnostics.

| | |
| --- | --- |
| Function | `.component_scale_display()` in [R/component-scale.R](../../R/component-scale.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.coefficient_block()`, `.plot_root_values()`, `.summary_blocks()` |

## Model and estimand of the SD at the reference design

The intercept is the root SD before allocation at zero nonintercept
predictors in the reporting basis. Slopes describe changes in log SD.
Explicit plans return no display blocks.

## Derivation

1. Retain the SD `sd` separately. Transform $`(0,\gamma^\top)^\top`$
   by the coefficient map from `BayesTools::bt_basis()` for design
   `d` when returning to original predictors. If centering makes this
   map nonunique, `.report_standardized()` selects the fitted basis
   and the display records the root label.
2. If the transformed vector is $`a`$, the transformed linear predictor
   has constant $`a_1`$. Thus `Z` has first entry $`t\exp(a_1)`$
   and remaining entries $`a_{-1}`$. Map each term to its displayed
   coordinates by `W` and preserve its event.

## What must not change

An exact zero intercept stays zero. This parameter is distinct from
an average of row SDs.

## Decisions

`2026-12-29-heterogeneity-at-the-scale-intercept`

## Checks

* `tests/testthat/test-component-scale.R`
* `tests/testthat/test-influence.R`
