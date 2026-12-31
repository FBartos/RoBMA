<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional heterogeneity and cluster location

`.cluster_location()` supplies the matching center.

| | |
| --- | --- |
| Function | `.within()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | none |
| Referred to by | [`.selection_repetitions()`](dot-selection_repetitions.md) |
| Name also occurs in | `.blup_draws()`, `.cluster_terms()`, `.conditional_effect_moments()`, `.context_draws()`, `.count_scores()`, `.loo_predictive_normal()`, `.new_cluster_scores()`, `.normal_change()`, `.normal_log_rows()`, `.ordinate_plan()`, `.pair_log_rows()`, `.prediction_draws()`, `.row_pure_gaussian_info()`, `.selection_repetitions()`, `.selection_replication()`, `.selection_z_density()`, `.studentized()`, `.z_cluster()`, `.z_cluster_variance()`, `.z_conditional_selected()` |

## Model and estimand of the two-level predictor

Given the standard normal cluster effect $`\gamma_g`$, a true contrast
has mean $`\mu_i+b_i\gamma_g`$ and residual SD $`u_i`$.
Let $`B,W`$ be the between and within shares of $`\tau_i^2`$ after
switching. Disabled variance is not redistributed.

## Derivation

Each innovation has unit variance. Their independent contributions have
variances $`\tau_i^2 B`$ and $`\tau_i^2 W`$. Thus `.within()` returns
$`u_i=\tau_i\sqrt W`$ and
`.cluster_location()` adds $`b_i\gamma_g=\tau_i\sqrt B\,\gamma_g`$
using the membership index. Without clusters $`(B,W)=(0,1)`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-sampling-graph.R`
