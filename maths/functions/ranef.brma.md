<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fitted contributions by random source

Decomposes fitted shifts for `ranef()`.

| | |
| --- | --- |
| Function | `ranef.brma()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.blup_draws()`](dot-blup_draws.md), [`.mv_random_shifts()`](dot-mv_random_shifts.md) |
| Referred to by | [`.mv_random_shifts()`](dot-mv_random_shifts.md) |
| Name also occurs in | none |

## Model and estimand of random contributions

In $`y=m+\sum_j u_j+e`$ the target for block $`j`$ is its contribution
on the observation scale, conditionally averaged for integrated Gaussian
effects. The total is their sum.
By default keep all draws. The list `conditional` conditions on `effect`,
the intercept inclusion or the union of location terms if there is no
intercept event, on `heterogeneity`, the inclusion of the reported random
effect (any for the total), or on both.

## Derivation

1. With known covariance use [`.mv_random_shifts()`](dot-mv_random_shifts.md) or the decomposition
   from `.fitted_selection()`. Otherwise subtract the fixed part from
   [`.blup_draws()`](dot-blup_draws.md). Subtract the cluster part again for the estimate residual.
2. With `expand` omitted, random formulas give one representative per
   group and indicator cell. Other fits give observation-level values.
   Varying loadings or scales within a cell and totals across blocks
   require expansion. Sum aligned contributions before `.estimate_result()`.

## What must not change

Sum aligned rows. The fixed bias adjustment cancels from the difference.

## Decisions

None recorded

## Checks

* `tests/testthat/test-estimates.R`
