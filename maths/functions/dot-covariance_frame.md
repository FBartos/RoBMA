<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Weighted Gaussian system for diagnostics

Constructs the covariance and working precision for influence calculations.

| | |
| --- | --- |
| Function | `.covariance_frame()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.gls_geometry()` |

## Model and estimand of cluster precision

Within each group $`y_i=m_i+b_i\gamma+e_i`$, with $`\gamma\sim N(0,1)`$,
$`b_i=\sqrt{\rho}\tau_i`$, and independent $`e_i\sim N(0,v_i)`$,
$`v_i=s_i^2+(1-\rho)\tau_i^2`$. The observation covariance is $`M`$.
The working precision uses case powers $`w_i`$ on the conditional row densities.

## Derivation

1. The shared intercept contributes `between`, $`B_{ij}=b_i b_j`$
   for matching groups and zero otherwise. Thus $`M=B+\mathrm{diag}(v)`$.
2. The powered kernel has exponent $`-w_i(y_i-m_i-b_i\gamma)^2/(2v_i)`$.
   Its normalizing multiplier relative to a normalized normal density is
   $`(2\pi v_i)^{(1-w_i)/2}/\sqrt{w_i}`$. It cancels in conditioning.
   Integrating the shared effect in this working system gives
   $`P=[B+\mathrm{diag}(v_i/w_i)]^{-1}=R^TR`$ by Cholesky.

## What must not change

Keep `M` unpowered. The returned `V` contains only $`s_i^2/w_i`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-influence.R`
* `tests/testthat/test-target-kernels.R`
* `maths/checks/prediction.wl`
