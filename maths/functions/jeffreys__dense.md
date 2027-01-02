<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Information from a correlated block

Uses two triangular solves to evaluate the contribution of a covariance block.

| | |
| --- | --- |
| Function | `jeffreys::dense()` in [src/jeffreys.h](../../src/jeffreys.h) |
| Refers to | none |
| Referred to by | [`.jeffreys_code()`](dot-jeffreys_code.md), [`JeffreysCov::logDensity()`](JeffreysCov__logDensity.md), [`rm_jeffreys_cov()`](rm_jeffreys_cov.md) |
| Name also occurs in | `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_paths.h`, `src/selection_types.h` |

## Model and estimand of the dense Jeffreys trace

For $`y \sim N(X\beta,M)`$ with known sampling covariance `V` and
random covariance $`T=t^2 S`$, return $`\mathrm{tr}[(M^{-1}T)^2]`$
for this block of $`M=V+T`$, holding `S` fixed.

## Derivation

**Step 1.** Solve $`M=LL^\top`$ by columns. Subtract the preceding column
products from each lower entry, then take the diagonal square root
or divide the remainder by $`L_{jj}`$. A nonpositive pivot gives NaN.

**Step 2.** Solve $`LB=T`$ by columns, then overwrite `B` by solving
$`B_{\mathrm{new}}L^\top=B_{\mathrm{old}}`$ by rows.

**Step 3.** The result $`B=L^{-1}TL^{-\top}=L^\top(M^{-1}T)L^{-\top}`$
is symmetric and similar to $`M^{-1}T`$. Hence `total` is

```math
\mathrm{tr}[(M^{-1}T)^2]=\mathrm{tr}(B^2)=\sum_{ij} B_{ij}^2.
```

## What must not change

Both triangles of `B` contribute. Only `M` must be positive definite.

## Decisions

None recorded

## Checks

`maths/checks/jeffreys.wl` and `tests/testthat/test-maths-declared-priors.R`.
