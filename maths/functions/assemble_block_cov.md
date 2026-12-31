<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The post-fit block covariance

Combines the kernel coefficients and row scales for one set of outcomes.

| | |
| --- | --- |
| Function | `assemble_block_cov()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | none |
| Referred to by | [`rm_jeffreys_cov()`](rm_jeffreys_cov.md), [`rm_mv_terms()`](rm_mv_terms.md), [`rm_selected_joint_rng_block()`](rm_selected_joint_rng_block.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the post-fit block covariance

For one draw let $`G`$ be the covariance of the random effects in
the block and $`V`$ the fixed contribution `Vb`. Return $`G`$ alone
or $`M=V+G`$ including sampling noise independent of the effects.
The caller supplies both terms for its target. For weighted leverage
and GVIF, `.marginal_inputs()` divides sampling and within-cluster variances
by the case power and leaves shared cluster covariance unchanged.

## Derivation

**Step 1.** A covariance basis `Kb` has coefficient $`w_j`$ from `weights`.
Multiplying a random effect by row SDs scales both covariance axes.
With owner $`o(j)`$ this gives

```math
G_{rc}=\sum_j w_j\tau_{o(j),r}\tau_{o(j),c}K_{j,rc}.
```

**Step 2.** For shared `tau_mat`, sum kernels first. For separate scales read
`tau_buf` for each owner. Mirror each lower entry, adding `Vb` once
when `add_sampling` is set.

## What must not change

Keep both axes in `sl.rows` order. Coefficients may be signed. An empty
kernel list means zero random covariance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-native-selection.R`
* `tests/testthat/test-phase-ab-regressions.R`
