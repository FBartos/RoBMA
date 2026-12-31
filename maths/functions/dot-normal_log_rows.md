<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian likelihood given retained effects

`.normal_conditional()` evaluates the normalized row factor.

| | |
| --- | --- |
| Function | `.normal_log_rows()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.bias_shift()`](dot-bias_shift.md), [`.selection_joint()`](dot-selection_joint.md), [`.selection_parts()`](dot-selection_parts.md), [`rm_normal_selection_loglik()`](rm_normal_selection_loglik.md) |
| Referred to by | [`.compile()`](dot-compile.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.target_log_lik()`](dot-target_log_lik.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `.selection_cluster_score()`, `.target_log_lik()`, `log_lik.brma()` |

## Model and estimand of the conditional normal likelihood

At one draw let $`m_i`$ include `.cluster_location()` and [`.bias_shift()`](dot-bias_shift.md).
Independent within and sampling deviations have variances $`u_i^2,s_i^2`$.
With observation power $`w_i`$ the target is the log of the powered
observation density given that draw, including any row publication rule.

## Derivation

**Step 1.** Convolution gives $`v_i=u_i^2+s_i^2`$, using `within` and `se`.

**Step 2.** With $`A_i`$ the log multiplier of [`.selection_parts()`](dot-selection_parts.md) (zero without
selection), [`rm_normal_selection_loglik()`](rm_normal_selection_loglik.md) evaluates

```math
\ell_i=w_i\left[-\tfrac12\{\log(2\pi v_i)+(y_i-m_i)^2/v_i\}+A_i\right].
```

## What must not change

Power the entire normalized factor. Vector reporting events use [`.selection_joint()`](dot-selection_joint.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-model-resolution.R`
