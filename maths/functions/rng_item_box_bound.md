<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The rejection bound for a Gaussian row

Bounds one factor in the rejection samplers for joint publication events.

| | |
| --- | --- |
| Function | `rng_item_box_bound()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | none |
| Referred to by | [`rng_sample_r1()`](rng_sample_r1.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the rejection bound for a Gaussian row

For signed mean $`m\in[l,h]`$ and fixed SD `sd` bound the log
expectation of the bin weights scaled to $`[0,1]`$.

## Derivation

**Step 1.** Subtract `baseline` $`b=\min_j w_j`$ using total probability one.
If $`P_j(m)`$ is the normal mass in bin $`j`$, then

```math
A(m)\le\min\left(1,b+\sum_j(w_j-b)\sup_{t\in[l,h]}P_j(t)\right).
```

**Step 2.** For endpoints $`a,c`$, the derivative is
$`[\phi((a-t)/s)-\phi((c-t)/s)]/s`$. A finite bin peaks at
its midpoint clipped to the mean range. Half-lines use the favorable
endpoint with limiting probability one at infinity. Sum in log space.

## What must not change

Different bins can peak at different means. Use the sum only as an envelope.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selected-joint-rng.R`
* `tests/testthat/test-phase-ab-regressions.R`
