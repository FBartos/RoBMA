<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The multivariate Jeffreys replay factor

Evaluates the prior correction for known sampling covariance.

| | |
| --- | --- |
| Function | `rm_jeffreys_cov()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.jeffreys_factor()`](dot-jeffreys_factor.md), [`JeffreysCov::logDensity()`](JeffreysCov__logDensity.md), [`assemble_block_cov()`](assemble_block_cov.md), [`jeffreys::dense()`](jeffreys__dense.md), [`jeffreys::log_density()`](jeffreys__log_density.md) |
| Referred to by | none |
| Name also occurs in | `.jeffreys_factor()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the multivariate Jeffreys replay factor

For each draw in [`.jeffreys_factor()`](dot-jeffreys_factor.md) return $`\log h`$ in the
conditional Gaussian scale prior $`h/t`$ of [`JeffreysCov::logDensity()`](JeffreysCov__logDensity.md).

## Derivation

1. [`assemble_block_cov()`](assemble_block_cov.md) without sampling produces $`T`$ including
   the scale. With $`M=V+T`$, [`jeffreys::dense()`](jeffreys__dense.md) at one therefore
   gives each block's $`\operatorname{tr}[(M^{-1}T)^2]`$.
2. Sum across blocks and use [`jeffreys::log_density()`](jeffreys__log_density.md) at one to return
   $`\tfrac12\log(\mathrm{trace}/r)`$ with the draw's rank `rank_s`.

## What must not change

The reciprocal scale is already accounted for. Use the pre-selection
covariance and the rank of the current allocation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-jeffreys.R`
