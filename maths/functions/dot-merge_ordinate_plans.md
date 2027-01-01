<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One posterior population across disjoint density plans

[`.ordinate_plan()`](dot-ordinate_plan.md) and `.merge_plan_list()` combine branches before the
single call to `BayesTools::bt_ordinate()` in [`.ordinate_result()`](dot-ordinate_result.md).

| | |
| --- | --- |
| Function | `.merge_ordinate_plans()` in [R/density-merge.R](../../R/density-merge.R) |
| Refers to | [`.ordinate_plan()`](dot-ordinate_plan.md), [`.ordinate_result()`](dot-ordinate_result.md), [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md) |
| Referred to by | [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Name also occurs in | `.merge_plan_list()`, `.ordinate_plan()` |

## Model and estimand of a mixture ordinate

Under the fitted posterior conditional on the requested event, let
$`J`$ partition continuous rows into branches and $`C`$ denote their
union. The continuous density, with atoms kept separately, is

```math
f(y)=\sum_j \Pr(C,J=j)\,\mathrm{E}[f_j(y\mid H)\mid C,J=j],
```

where $`H`$ denotes the nuisance coordinates within a branch.
Branch supports may overlap even though the row sets are disjoint.

## Derivation

1. With all rows used, each branch mean is multiplied by its row count
   divided by the full event count. Scatter `x`, bounds, exact Gaussian
   parameters, direct masks and display values into `idx_a` and `idx_b`.
   Offset the second stratum labels and use separate nuisance columns.
2. `map_a` and `map_b` send each request back to its local row. Scatter
   kernels, inverse values, log Jacobians and direct densities back in
   request order. Keep the maximum quadrature diagnostic. For directional
   limits, ordinary rows need the same physical point `at_zero` on both
   sides and in the mean. For repeated targets [`.ordinate_plan()`](dot-ordinate_plan.md) leaves
   it unset, so ordinary rows receive the direction codes instead.
3. `.merge_plan_list()` repeats the operation on sorted unions of indices.
   [`.robma_ordinate_plan()`](dot-robma_ordinate_plan.md) passes the combined rows for one budget and one
   chain-based error calculation. A logistic chart takes precedence.

## What must not change

Keep posterior row multiplicities, chain order and the full population
denominator. Strata separate numerical work without reweighting branches.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-ordered-tests.R`, `tests/testthat/test-maths-ordered-tests-branches.R`
and `tests/testthat/test-ordered-levels.R`.
