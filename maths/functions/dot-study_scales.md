<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Heterogeneity SD by row

| | |
| --- | --- |
| Function | `.study_scales()` in [R/variance.R](../../R/variance.R) |
| Refers to | [`.component_scales()`](dot-component_scales.md) |
| Referred to by | [`.cluster_terms()`](dot-cluster_terms.md), [`.jeffreys_factor()`](dot-jeffreys_factor.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.scalar_plan()`](dot-scalar_plan.md), [`.scale_plan()`](dot-scale_plan.md), [`.target_log_lik()`](dot-target_log_lik.md), [`.tau_draws()`](dot-tau_draws.md) |
| Name also occurs in | `.cluster_terms()`, `.context_draws()`, `.division_plan()`, `.grouped_context()`, `.jeffreys_factor()`, `.joint_log_lik()`, `.latent_cov()`, `.ordinate_plan()`, `.scalar_plan()`, `.selection_z_density()`, `.tau_draws()`, `.z_cluster()`, `.z_conditional_selected()`, `.z_conducted_batch()` |

## Model and estimand of the row scale

For each draw, the SD at zero predictors is $`t`$. With fitted
nonintercept scale row $`z_i`$, the root SD is
$`t_i=t\exp(z_i^\top b)`$. For separate block scales return
$`\sqrt{\sum_k s_{ik}^2}`$ using the SDs of [`.component_scales()`](dot-component_scales.md).

## Derivation

Select slope `ids`, obtain `X` from the fit or pass the design and
prediction frame to `BayesTools::bt_design_at()`, then multiply
`tau` by the exponential of the slope product. No slopes gives `tau`.

## What must not change

Slopes act on log SD. This scale precedes the row projection through
random slopes or a known group covariance.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-component-scale.R`.
