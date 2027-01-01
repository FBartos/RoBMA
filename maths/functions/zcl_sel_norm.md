<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The conditional z normalizer

Integrates a publication weight function over the inner normal distribution.

| | |
| --- | --- |
| Function | `zcl_sel_norm()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`log_norm_interval()`](log_norm_interval.md) |
| Referred to by | [`zcl_integrate_1d()`](zcl_integrate_1d.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the conditional z normalizer

For $`Z\sim N(m,\sigma^2)`$ and increasing z cuts, return
$`A(m)=E[w(Z)]`$ at a fixed latent context.

## Derivation

**Step 1.** Extend `cuts` by infinite endpoints. Standardize them as
$`a_j=(c_j-m)/\sigma`$. Integrating the normal density over each
bin cancels its SD factor and gives

```math
A(m)=\sum_j w_j[\Phi(a_{j+1})-\Phi(a_j)].
```

**Step 2.** `prev_tail` and `cur_tail` hold the smaller tails. Reflect positive
bins. Across zero, add the two half-erf terms when both bounds
are within one SD of zero to avoid cancellation. Otherwise subtract
the exterior tails from one. `zcl_log_sel_norm()` combines log interval
masses from [`log_norm_interval()`](log_norm_interval.md) with a maximum-shifted sum.

## What must not change

These cuts are already in z units and increase. The likelihood's
descending bin order would reverse the weights.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-maths-native-selection.R`
