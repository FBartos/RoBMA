<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Correlation in a named covariance block

Binds a local pair to its fitted coordinates for [`.block_target()`](dot-block_target.md).

| | |
| --- | --- |
| Function | `.block_correlation()` in [R/hypothesis-allocation.R](../../R/hypothesis-allocation.R) |
| Refers to | [`.block_target()`](dot-block_target.md), [`.cpc_target()`](dot-cpc_target.md) |
| Referred to by | none |
| Name also occurs in | `.block_target()` |

## Model and estimand of a block correlation

For Gaussian coefficients of block $`b`$ with covariance $`\Sigma_b`$,
the target is $`\Sigma_{b,ij}/\sqrt{\Sigma_{b,ii}\Sigma_{b,jj}}`$
on draws with the block active and both variances positive.

## Derivation

1. Intersect every gate on the block path in `enabled`. Require positive
   root scale or, for independent axes, the corresponding positive SD event.
   A common positive variance factor cancels from the ratio.
2. For exchangeable units use `.unit_target()`. Otherwise use the original
   basis rotation, direct scalar law or [`.cpc_target()`](dot-cpc_target.md) for a partial
   correlation representation. Map local identifiers through `ids` and
   attach the qualifying `rows`.

## What must not change

Keep the selected block's prior and draw columns together even when labels repeat.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
* `tests/testthat/test-exchangeable.R`
