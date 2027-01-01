<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The product publication block

Generates new joint responses for [`.selected_joint_rng()`](dot-selected_joint_rng.md).

| | |
| --- | --- |
| Function | `rm_selected_joint_rng_block()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.selected_joint_rng()`](dot-selected_joint_rng.md), [`assemble_block_cov()`](assemble_block_cov.md), [`rng_sample_nested()`](rng_sample_nested.md), [`rng_sample_r1()`](rng_sample_r1.md), [`rng_sel_intervals()`](rng_sel_intervals.md) |
| Referred to by | [`.selected_joint_rng()`](dot-selected_joint_rng.md) |
| Name also occurs in | `.selected_joint_rng()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the product publication block

For each supplied context in [`.selected_joint_rng()`](dot-selected_joint_rng.md) let $`P=N(\mu,M)`$
be the candidate law conditional on retained sources. Return a fresh
draw from $`W(y)P(dy)/E_P W(Y)`$, where $`W`$ multiplies active
row weights, or signal an unhandled draw.

## Derivation

1. Slice the supplied covariance or assemble `M` from `fixed` and
   integrated kernels with their owning row scales on both axes as in
   [`assemble_block_cov()`](assemble_block_cov.md). `rows` indexes draws and `idx` indexes outcomes.
2. For diagonal `M` the expectation factors. Draw each eligible row
   by [`rng_sel_intervals()`](rng_sel_intervals.md) and the rest with ordinary Gaussian noise.
3. Otherwise try [`rng_sample_r1()`](rng_sample_r1.md) for verified one-factor structure,
   then [`rng_sample_nested()`](rng_sample_nested.md) for nested structure in SE or unit scales.
   Integrating their shared factors gives the full candidate covariance.

## What must not change

Write `out` only for successful whole blocks. `handled` leaves other
draws to the R sampler. Best selection has a different event.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-selected-joint-rng.R`
