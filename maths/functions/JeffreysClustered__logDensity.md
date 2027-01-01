<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The clustered Jeffreys prior

Evaluates the `drmjeffreys` scale node written by [`.jeffreys_code()`](dot-jeffreys_code.md).

| | |
| --- | --- |
| Function | `JeffreysClustered::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.jeffreys_code()`](dot-jeffreys_code.md), [`jeffreys::clustered()`](jeffreys__clustered.md) |
| Referred to by | [`JeffreysCov::logDensity()`](JeffreysCov__logDensity.md), [`rm_jeffreys()`](rm_jeffreys.md) |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the clustered Jeffreys prior

For $`t>0`$ (`x[0]`), conditional on relative variances `amount`
$`a_i`$ and share $`\rho`$, let $`Y\sim N(\mu,M)`$ before selection.
Within independent groups $`M=V+T`$, with diagonal sampling variance
$`V`$ and $`T=t^2[(1-\rho)\operatorname{diag}(a)+\rho\sqrt a\sqrt a^\top]`$.
`drmjeffreys` returns the log Jeffreys prior scaled by $`1/\sqrt{2r}`$,
where $`r`$ is the rank of the full random covariance.

## Derivation

**Step 1.** With $`M'=2T/t`$, the normal covariance score is half a centered
quadratic in a standard normal with matrix $`M^{-1/2}M'M^{-1/2}`$.
Each squared independent normal has variance two, so diagonalizing gives

```math
I(t)=\tfrac12\operatorname{tr}[(M^{-1}M')^2]=2\operatorname{tr}[(M^{-1}T)^2]/t^2.
```

**Step 2.** For each group write $`M=D+ll^\top`$ with $`l=t\sqrt{\rho a}`$.
The inverse update gives $`M^{-1}T=I-M^{-1}V=W+uz^\top`$ with
$`W=I-D^{-1}V`$, $`u=D^{-1}l`$, $`z=Vu/(1+l^\top u)`$.
[`jeffreys::clustered()`](jeffreys__clustered.md) adds
$`\operatorname{tr}(W^2)+2z^\top Wu+(z^\top u)^2`$ to `trace`.

**Step 3.** `finish` returns $`\tfrac12\log(\mathrm{trace}/r)-\log t`$.
Positive relative scales give `n` directions except at share one,
where each group contributes one.

## What must not change

This improper prior has a common large-scale coefficient. Use the
rank at the actual share, even at a point mass.

## Decisions

None recorded

## Checks

* `tests/testthat/test-jeffreys.R`
