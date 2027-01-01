<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Residual and outcome funnel coordinates

Prepares funnel data for both rendering paths.

| | |
| --- | --- |
| Function | `.chart_funnel()` in [R/plots-funnel.R](../../R/plots-funnel.R) |
| Refers to | [`.chart_funnel_bands()`](dot-chart_funnel_bands.md) |
| Referred to by | [`.chart_funnel_bands()`](dot-chart_funnel_bands.md) |
| Name also occurs in | `.chart_prepare()` |

## Model and estimand of residual funnels

Use observed effects and their SEs in outcome mode. For residuals,
the reference at SE $`s`$ is $`N(0,s^2)`$ about zero. The observed
quantity follows the selected residual method and unit.

## Derivation

1. For deletion coordinates take `rstudent`'s normal score $`z`$ and
   plot $`sz`$. For standardized and outcome modes use the returned
   residual and corresponding SE.
2. Multiply standard normal quantiles by `grid` to obtain residual
   limits. Outcome limits come from [`.chart_funnel_bands()`](dot-chart_funnel_bands.md).

## What must not change

LOO-PIT conditions on deletion. A fitted prediction depth does not apply.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
