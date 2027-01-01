<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The one-factor publication draw

Draws the common factor before completing individual observations.

| | |
| --- | --- |
| Function | `rng_sample_r1()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`rng_item_box_bound()`](rng_item_box_bound.md), [`rng_sel_intervals()`](rng_sel_intervals.md) |
| Referred to by | [`rm_selected_joint_rng_block()`](rm_selected_joint_rng_block.md), [`rng_sample_nested()`](rng_sample_nested.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the one-factor publication draw

Let $`Y_i=\mu_i+l_iZ+s_iU_i`$ for independent standard normals.
Return a joint draw tilted by the product of active row weights.

## Derivation

1. `rng_detect_r1()` uses correlations $`C_{ij}=u_i u_j`$ off diagonal.
   Recover $`u_i^2=C_{ij}C_{ih}/C_{jh}`$, infer other signed loadings,
   and verify all pairs. Multiply $`u_i,\sqrt{1-u_i^2}`$ by marginal
   SDs to get `loading` and `resid`.
2. Integrating out independent rows gives factor density proportional to
   $`\phi(z)\prod_i A_i(z)`$, with `tot_i` the log expectation of the
   weight at mean $`\mu_i+l_i z`$. Constant factors cancel.
3. On cell $`C`$ bound the product by $`B_C`$ via [`rng_item_box_bound()`](rng_item_box_bound.md).
   Sample a cell proportional to $`B_C P(Z\in C)`$, then a truncated
   standard normal in it. The proposal is proportional to $`B_C\phi(z)`$.
   Accept with probability $`\prod_{i\in\mathrm{varying}}A_i(z)/B_C`$
   using `dens` minus `bound`. Split rejected cells and update areas.
4. Given the accepted `z` draw independent tilted innovations as in
   [`rng_sel_intervals()`](rng_sel_intervals.md) and ordinary normals for exempt rows.

## What must not change

Exempt rows still share the accepted factor. Budget exhaustion returns
failure.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selected-joint-rng.R`
* `tests/testthat/test-phase-ab-regressions.R`
