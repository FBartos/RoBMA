<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The precision availability diagnostic

Checks whether a covariance block supports the requested precision calculation.

| | |
| --- | --- |
| Function | `block_rcond1()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | none |
| Referred to by | [`rm_mv_block_score()`](rm_mv_block_score.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the precision availability diagnostic

For positive definite block covariance $`M`$, estimate the reciprocal
condition number $`1/(\|M\|_1\|M^{-1}\|_1)`$ before using its precision.

## Derivation

1. `mat_norm1` takes the largest absolute column sum. For one row return
   one. For two, the adjugate has the same norm as `M`, giving
   $`\det(M)/\|M\|_1^2`$.
2. Otherwise `chol_lower()` supplies $`LL^\top=M`$. `invert_lower()`
   solves $`LB=I`$ columnwise and `precision_from_linv()` forms
   $`Q=B^\top B`$. Return the reciprocal product of `nm` and `nq`.

## What must not change

A precision refusal is specific to the requesting calculation. It need
not invalidate a joint density.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
* `tests/testthat/test-influence.R`
