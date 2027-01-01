<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior means and gate frequencies

Extracts named coefficients and inclusion probabilities.

| | |
| --- | --- |
| Function | `coef.brma()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.summary_blocks()`](dot-summary_blocks.md) |
| Referred to by | [`.summary_blocks()`](dot-summary_blocks.md) |
| Name also occurs in | none |

## Model and estimand of coefficient means

For each reported coordinate $`h`$ return $`E[h\mid y]`$ on its
defined population. For a model event $`A`$ return $`\Pr(A\mid y)`$.

## Derivation

1. Obtain uncompressed original-basis columns from [`.summary_blocks()`](dot-summary_blocks.md).
   `coefficient_coding` selects effects of levels or design columns.
   Use `colMeans`, omitting undefined variance coordinates. Empty
   defined populations give missing means.
2. Average each requested indicator over all draws. Count alternative
   bias mechanisms together for the overall bias frequency.

## What must not change

Keep excluded draws in unconditional means when their value is defined.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
