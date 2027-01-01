<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior means for the fitted rows

Reduces conditional means and scale draws for `fitted()`.

| | |
| --- | --- |
| Function | `fitted.brma()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.blup_draws()`](dot-blup_draws.md), [`.estimate_rows()`](dot-estimate_rows.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of fitted values

Given posterior rows in event $`A`$, let $`m_{di}`$ be the fixed location
plus the conditional shifts at the requested depth. The location target
is $`E[g(m_{di})\mid y,A]`$. Scale targets are means of the row SDs.

## Derivation

1. Map depth to [`.blup_draws()`](dot-blup_draws.md) and apply `.est_effect()` to every row.
2. `average` divides the column sums by the count retained by
   [`.estimate_rows()`](dot-estimate_rows.md). Random formulas use the separately filtered
   component matrices of `.scale_predictions()`.

## What must not change

Transform before averaging. Each component keeps its own inclusion event.

## Decisions

None recorded

## Checks

* `tests/testthat/test-estimates.R`
