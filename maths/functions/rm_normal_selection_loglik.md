<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The conditional Gaussian row log likelihood

Scores the original observations one row and one draw at a time.

| | |
| --- | --- |
| Function | `rm_normal_selection_loglik()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`eval_selection_log_norm()`](eval_selection_log_norm.md) |
| Referred to by | [`.normal_log_rows()`](dot-normal_log_rows.md), [`eval_selection_log_norm()`](eval_selection_log_norm.md), [`rm_normal_selection_cond_loglik()`](rm_normal_selection_cond_loglik.md) |
| Name also occurs in | `.normal_conditional()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the conditional Gaussian row log likelihood

Given retained effects and a draw in `.normal_conditional()`, let
$`Y_i\sim N(m_i,v_i)`$ before selection with `loc` $`m_i`$ and
$`v_i=\mathrm{se}_i^2+\mathrm{within}_i^2`$. Publication tilts this
density by a relative weight $`h_i`$ on the oriented outcome. Return
each normalized log density times the observation power $`a_i`$.

## Derivation

**Step 1.** `region` selects $`w_i=h_i(dy_i)`$ for direction $`d=\pm1`$.
[`eval_selection_log_norm()`](eval_selection_log_norm.md) uses $`dm_i`$, SD $`\sqrt{v_i}`$ and
z cuts multiplied by the sampling SE to get $`\log A_i=\log E[h_i(dY_i)]`$.
Reflection has unit absolute Jacobian.

**Step 2.** The normal density includes the reciprocal SD. With `r` $`=y_i-m_i`$,
`out_j` receives

```math
a_i[-\tfrac12(\log(2\pi)+\log v_i+r^2/v_i)+\log w_i-\log A_i].
```

## What must not change

For exempt or ordinary rows both selection terms vanish. `obs_w`
powers the complete factor.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-native-selection.R`
* `tests/testthat/test-phase-ab-regressions.R`
