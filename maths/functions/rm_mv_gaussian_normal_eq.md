<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The likelihood terms of a Gaussian coordinate

Supplies the normal equations for location changes in [`.ordinate_plan()`](dot-ordinate_plan.md).

| | |
| --- | --- |
| Function | `rm_mv_gaussian_normal_eq()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Referred to by | none |
| Name also occurs in | `.ordinate_plan()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the likelihood terms of a Gaussian coordinate

At a retained draw change a scalar coordinate by $`h`$, shifting
the observation mean by $`h\theta`$ with covariance $`M`$ fixed.
Return the likelihood precision and gradient for this coordinate.

## Derivation

**Step 1.** In the log likelihood ratio the determinant and normal constant cancel.
With `resid` $`r`$ and $`Q=M^{-1}`$, expansion gives

```math
-\tfrac12[(r-h\theta)^\top Q(r-h\theta)-r^\top Qr]=h\theta^\top Qr-\tfrac12 h^2\theta^\top Q\theta.
```

**Step 2.** For each block solve with the lower covariance factor `L` for
`w_th` and `w_res`. Add the squared norm of the first to `prec_out`
and their dot product to `grad_out`. A singleton divides products by
its variance. With no random kernels reuse the sampling factor.

**Step 3.** The shortcut requires positive singleton variances and successful
block Cholesky factors but omits the prescribed reciprocal condition
check. [`.ordinate_plan()`](dot-ordinate_plan.md) reports factorization failure as singularity.

## What must not change

The caller adds prior terms. A coordinate that changes covariance or
selection normalization does not have this quadratic alone.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
