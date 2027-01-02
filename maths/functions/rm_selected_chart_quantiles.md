<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The predictive chart quantiles

Builds the bin integrals and search limits for [`solve_selected_quantiles()`](solve_selected_quantiles.md).

| | |
| --- | --- |
| Function | `rm_selected_chart_quantiles()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.chart_quantile()`](dot-chart_quantile.md), [`log_norm_interval()`](log_norm_interval.md), [`solve_selected_quantiles()`](solve_selected_quantiles.md) |
| Referred to by | none |
| Name also occurs in | `.chart_quantile()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the predictive chart quantiles

For [`.chart_quantile()`](dot-chart_quantile.md) choose a component with mass $`p_i`$. Within
it weight $`N(\mu_i,s_i^2)`$ by `omega` on increasing bins. Return
quantiles of the resulting mixture including the supplied atoms.

## Derivation

**Step 1.** For normal CDF $`H_i`$ compute `bm_row` and `norm_i` as

```math
P_{ij}=H_i(b_{j+1})-H_i(b_j),\qquad A_i=\sum_j\omega_{ij}P_{ij}.
```

**Step 2.** Set `adj` to $`p_i\omega_{ij}/A_i`$. Sum $`\mathrm{adj}_{ij}P_{ij}`$
into `bin_tot` and then `prefix`. Use compensated sums and, for tiny
normalizers, [`log_norm_interval()`](log_norm_interval.md) and log weights.

**Step 3.** Extend the range of $`\mu_i\pm12s_i`$ to include all atoms.
[`solve_selected_quantiles()`](solve_selected_quantiles.md) checks the upper endpoint but skips the
lower check at an atom, so it can return that atom for a quantile
strictly below it.

## What must not change

Each component retains its original probability. A jump at the lower
endpoint $`l`$ crosses the target when $`F(l^-)<q\le F(l)`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-maths-prediction.R`
