<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The selected row innovation

Splits one conditional Gaussian draw into a bin choice and a truncated innovation.

| | |
| --- | --- |
| Function | `rng_sel_intervals()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`log_norm_interval()`](log_norm_interval.md) |
| Referred to by | [`rm_selected_joint_rng_block()`](rm_selected_joint_rng_block.md), [`rng_sample_r1()`](rng_sample_r1.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the selected row innovation

Conditional on shared factors let $`Y=m+sU`$, $`U\sim N(0,1)`$
before selection. Under bin weights `w` on $`dY/\mathrm{se}`$,
$`d=\pm1`$, return the signed innovation intervals, log bin masses
and log total for sampling.

## Derivation

**Step 1.** In `smu` use $`dm`$. Descending cuts become
$`a_j=(c_j\mathrm{se}-dm)/s`$ for $`dU`$. The absolute Jacobian
$`s`$ cancels the normal density scale.

**Step 2.** `rng_log_interval_mass()` reflects right tails and subtracts as in
[`log_norm_interval()`](log_norm_interval.md). Sum `mass_out` on the log scale:

```math
M_j=w_j[\Phi(a_j)-\Phi(a_{j+1})],\qquad \mathrm{tot\_out}=\log\sum_j M_j.
```

**Step 3.** `rng_sample_sel_innov()` uses `rng_sample_log_index()` to draw a bin
proportional to $`M_j`$ by cumulative sums after removing the
maximum log weight. For $`v\sim U(0,1)`$, `rng_trunc_norm()` inverts
$`(1-v)\Phi(a_{j+1})+v\Phi(a_j)`$ in log space, reflecting right
tails first. Undo the reflection and multiply by `sign` to recover `U`.

## What must not change

A zero weight excludes the bin. Keep the original sampling SE when the
conditional SD differs.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selected-joint-rng.R`
* `tests/testthat/test-phase-ab-regressions.R`
