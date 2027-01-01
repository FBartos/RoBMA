<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior summaries of a reported block

Reduces each block of [`.summary_blocks()`](dot-summary_blocks.md) for [`summary.brma()`](summary.brma.md).

| | |
| --- | --- |
| Function | `.estimate_bt_table()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.summary_blocks()`](dot-summary_blocks.md), [`summary.brma()`](summary.brma.md) |
| Referred to by | [`summary.brma()`](summary.brma.md) |
| Name also occurs in | `summary.brma()` |

## Model and estimand of posterior table entries

For the empirical posterior on retained indices $`I`$, report mean,
sample SD and quantiles of each column $`x`$ on the requested population.

## Derivation

1. For a conditional table intersect with `block`'s event. Omit
   undefined variance entries columnwise. The mean is
   $`|I|^{-1}\sum_{d\in I}x_d`$ and sample variance divides the
   centered sum of squares by $`|I|-1`$ where defined.
2. Pass `values` and `probs` to `BayesTools::bt_summary()` with
   `na.rm` for variance blocks and chain IDs only for requested
   unconditional diagnostics. Empty subsets yield missing estimates.

## What must not change

Conditional subsets are not chains. Show partial definitions rather
than replacing missing correlations with zero.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
