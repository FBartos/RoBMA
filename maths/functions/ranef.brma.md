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
Which model event should condition a random contribution is Not stated.
The current default keeps draws with location inclusion.

## Derivation

1. With known covariance use [`.mv_random_shifts()`](dot-mv_random_shifts.md) or the decomposition
   from `.fitted_selection()`. Otherwise subtract the fixed part from
   [`.blup_draws()`](dot-blup_draws.md). Subtract the cluster part again for the estimate residual.
2. Select group representatives only when their loadings agree, or expand
   to fitted rows and add corresponding columns for a total. Conditional
   output passes the default location event to `.estimate_result()`.

## What must not change

Sum aligned rows. The fixed bias adjustment cancels from the difference.

## Decisions

None recorded

## Checks

* `tests/testthat/test-estimates.R`
