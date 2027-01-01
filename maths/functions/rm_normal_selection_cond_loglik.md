<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The conditional ordinate likelihood

Evaluates the candidate grid prepared by [`.ordinate_plan()`](dot-ordinate_plan.md).

| | |
| --- | --- |
| Function | `rm_normal_selection_cond_loglik()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.ordinate_plan()`](dot-ordinate_plan.md), [`rm_normal_selection_loglik()`](rm_normal_selection_loglik.md) |
| Referred to by | [`eval_selection_log_norm()`](eval_selection_log_norm.md) |
| Name also occurs in | `.ordinate_plan()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the conditional ordinate likelihood

For each candidate `e` return the sum over observations of the log
factors in [`rm_normal_selection_loglik()`](rm_normal_selection_loglik.md) at the modified parameter,
holding the other coordinates of draw `idx[e]` fixed.

## Derivation

**Step 1.** Write $`m,t`$ for `base_loc` and `base_within`, $`d`$ for
`delta[e]` and $`b`$ for `shift`. The four modes supply

```math
(m',t')=(m+db,t),\quad(m,d),\quad(m,td),\quad(m,t\exp(db)),
```

respectively for a location shift, replacement SD, SD multiplier or
log-scale shift.

**Step 2.** Substitute $`m'`$ and $`v'=\mathrm{se}^2+(t')^2`$ in both the
Gaussian and selection integral. Mode zero can reuse the variance,
normal constant and observed log weight. Sum the powered terms in `out`.

## What must not change

A new location changes the normalizer even if the variance is unchanged.
This is a likelihood evaluation, so changing the proposed coordinate
adds no prior or transformation Jacobian here.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
