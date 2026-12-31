<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The block Jeffreys prior

Evaluates the `drmjeffreyscov` scale node written by [`.jeffreys_code()`](dot-jeffreys_code.md).

| | |
| --- | --- |
| Function | `JeffreysCov::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.jeffreys_code()`](dot-jeffreys_code.md), [`JeffreysClustered::logDensity()`](JeffreysClustered__logDensity.md), [`jeffreys::dense()`](jeffreys__dense.md) |
| Referred to by | [`rm_jeffreys_cov()`](rm_jeffreys_cov.md) |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the block Jeffreys prior

`drmjeffreyscov` returns the conditional log prior of scale $`t>0`$
in the pre-selection Gaussian model $`M=V+T`$, $`T=t^2S`$, holding
shares, correlations and relative SDs fixed. With $`r=\operatorname{rank}(S)`$
its density is $`\sqrt{\operatorname{tr}[(M^{-1}T)^2]/r}/t`$ by
[`JeffreysClustered::logDensity()`](JeffreysClustered__logDensity.md).

## Derivation

1. For each block in [`.jeffreys_code()`](dot-jeffreys_code.md) form `S` by summing `K` with
   coefficients `p[2]` and multiplying both axes by `relative`.
2. With $`M=LL^\top`$, cyclic permutation in the trace gives
   $`\operatorname{tr}[(M^{-1}T)^2]=\|L^{-1}TL^{-\top}\|_F^2`$.
   [`jeffreys::dense()`](jeffreys__dense.md) obtains this sum of squares by triangular solves.
3. Sum `trace` across blocks, then `finish` returns
   $`\tfrac12\log(\mathrm{trace}/r)-\log t`$ with rank `p[5][0]`.

## What must not change

Use one rank and one logarithm for the whole model.

## Decisions

None recorded

## Checks

* `tests/testthat/test-jeffreys.R`
