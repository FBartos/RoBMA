<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random variation in sampling constraints

Supplies the rank tests in [`.check_redundant()`](dot-check_redundant.md) and [`.improper_state()`](dot-improper_state.md).

| | |
| --- | --- |
| Function | `.random_constraints()` in [R/request.R](../../R/request.R) |
| Refers to | [`.check_redundant()`](dot-check_redundant.md), [`.improper_state()`](dot-improper_state.md) |
| Referred to by | [`.check_redundant()`](dot-check_redundant.md) |
| Name also occurs in | `.check_redundant()`, `.improper_redundancy()` |

## Model and estimand of the projected random span

For a basis `N` of sampling constraints and random effect
$`u\sim N(0,t^2 S)`$, find columns spanning the variation in
$`N^\top u`$ at positive SD and the supplied scale slopes.

## Derivation

**Step 1.** Use the covariance kernels at zero coefficient correlation,
retaining active components at the first representative share
from `.jeffreys_shares()`. On constrained rows with positive
diagonal write each kernel $`K=DCD`$, with SDs `sd`.

**Step 2.** Split the correlation `C` into connected blocks after dropping
entries below $`10^{-12}`$ in magnitude. Retain eigenvectors
`U` above $`10^{-12}`$ of the largest eigenvalue. Positive
eigenvalue square roots do not affect the span.

**Step 3.** For $`r_i=\log D_{ii}+z_i^\top b`$ (`relative`), concatenate
the block projections, rescaling each by a common positive number.

```math
N_{\rm block}^\top\mathrm{diag}(\exp(r_i-\max r))U.
```

`.constraint_rank()` counts singular values above $`10^{-11}`$.

## What must not change

These are columns for rank testing only. Their products do not
reconstruct the covariance after rescaling.

## Decisions

None recorded

## Checks

`tests/testthat/test-redundant-estimates.R`.
