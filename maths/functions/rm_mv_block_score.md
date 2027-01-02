<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The Gaussian block location score

Applies a single block precision for `.mv_block_score()` and prediction.

| | |
| --- | --- |
| Function | `rm_mv_block_score()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.reconstruct_selection()`](dot-reconstruct_selection.md), [`block_rcond1()`](block_rcond1.md), [`rm_mv_cond_moments()`](rm_mv_cond_moments.md) |
| Referred to by | none |
| Name also occurs in | `.covariance_shift()`, `.mv_block_score()`, `.reconstruct_selection()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the Gaussian block location score

For residual $`r=y-m`$ and fixed outcome covariance $`M`$ return
the score $`\nabla_m\log N(y;m,M)=M^{-1}r`$ or the same linear map
on the supplied right side for conditional prediction. For fitted
selection components [`.reconstruct_selection()`](dot-reconstruct_selection.md) multiplies this result by
each component covariance, using the same original sampling
covariance as [`rm_mv_cond_moments()`](rm_mv_cond_moments.md).

## Derivation

1. Differentiating $`-r^\top M^{-1}r/2`$ gives the positive sign.
   The normal constant and determinant are independent of location.
2. For one row divide by `v`. For two with diagonals `v` and `u` and
   covariance `b` use the adjugate divided by $`vu-b^2`$. Otherwise
   form `Q` as in [`block_rcond1()`](block_rcond1.md) and apply it to `rhs`.

## What must not change

`res` already contains just the block. Index the covariance and scales
with `rows` in that same order.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
