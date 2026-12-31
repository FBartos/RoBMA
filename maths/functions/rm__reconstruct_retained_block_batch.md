<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian deviations for retained random sources

Maps stored or fresh standard normals to the context used by [`.selection_frame()`](dot-selection_frame.md).

| | |
| --- | --- |
| Function | `rm::reconstruct_retained_block_batch()` in [src/rm_selection_batch.h](../../src/rm_selection_batch.h) |
| Refers to | [`.selection_frame()`](dot-selection_frame.md) |
| Referred to by | [`.selection_frame()`](dot-selection_frame.md) |
| Name also occurs in | `src/rm_selection_batch.h`, `src/selection_r.cpp` |

## Model and estimand of a retained source

For one draw let $`K_j`$ be the basis matrices, $`w_j`$ their
coefficients and $`D`$ the diagonal matrix of physical scales.
The source has population law $`N(0,D(\sum_j w_j K_j)D)`$.
Reconstruct its realization for the supplied innovation $`z`$.

## Derivation

1. Form `shape` $`=\sum_j w_j K_j`$. Pass it to BayesTools
   `bt::cholesky_lower()` with singular support allowed for
   $`LL^\top=\mathrm{shape}`$.
2. Return $`DLz`$. For $`z\sim N(0,I)`$ its covariance is
   $`DLL^\top D`$. With fitted innovations use the same triangular
   factor and coordinate order as in fitting.

## What must not change

Apply both scale factors in the covariance and preserve zero directions.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-reconstruction.R` and `tests/testthat/test-maths-reconstruction-coordinates.R`.
