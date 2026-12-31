<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fitted contributions by random source

Decomposes fitted shifts for `ranef()`.

| | |
| --- | --- |
| Function | `ranef.brma()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.effect_draws()`](dot-effect_draws.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of random contributions

In $`y=m+\sum_j u_j+e`$ the target for block $`j`$ is its contribution
on the observation scale, drawn from its posterior by [`.effect_draws()`](dot-effect_draws.md).
The total is their sum.
By default keep all draws. The list `conditional` conditions on `effect`,
the intercept inclusion or the union of location terms if there is no
intercept event, on `heterogeneity`, the inclusion of the reported random
effect (any for the total), or on both.

## Derivation

1. Take the joint draws of all blocks from [`.effect_draws()`](dot-effect_draws.md).
2. With `expand` omitted, random formulas give one representative per
   group and indicator cell. Other fits give observation-level values.
   Varying loadings or scales within a cell and totals across blocks
   require expansion. Sum aligned contributions before `.estimate_result()`.

## What must not change

Sum aligned rows. The fixed bias adjustment cancels from the difference.

## Decisions

2026-12-31-full-uncertainty-of-random-effects

## Checks

* `tests/testthat/test-estimates.R`
