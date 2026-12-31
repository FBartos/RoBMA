<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The post-fit row log normalizer

Integrates publication weights for [`rm_normal_selection_loglik()`](rm_normal_selection_loglik.md) and [`rm_normal_selection_cond_loglik()`](rm_normal_selection_cond_loglik.md).

| | |
| --- | --- |
| Function | `eval_selection_log_norm()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`rm_normal_selection_cond_loglik()`](rm_normal_selection_cond_loglik.md), [`rm_normal_selection_loglik()`](rm_normal_selection_loglik.md) |
| Referred to by | [`rm_normal_selection_loglik()`](rm_normal_selection_loglik.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the post-fit row log normalizer

For signed outcome $`X\sim N(m,s^2)`$ with `sm` $`=m`$ and
`inv_sd` $`=1/s`$, compute the log expectation of the step weights
`omega` at the specified draw.

## Derivation

**Step 1.** Each weight multiplies the probability between `lo_buf` and `hi_buf`.
Standardize both endpoints. The normal scale cancels the Jacobian.

```math
A=\sum_b\omega_b[\Phi((h_b-m)/s)-\Phi((l_b-m)/s)].
```

**Step 2.** With open ends reuse adjacent tails, starting with the survival
probability at the first lower edge. Use reflected differences on
the right. For tiny `norm` sum log weights plus log interval masses
from `log_phi_interval_cpp()` relative to their largest term.

## What must not change

Zero-weight bins contribute nothing. A zero total cannot define the
selected law.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-native-selection.R`
* `tests/testthat/test-phase-ab-regressions.R`
