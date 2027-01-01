<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mean of the row scales

| | |
| --- | --- |
| Function | `.tau_draws()` in [R/variance.R](../../R/variance.R) |
| Refers to | [`.pooled_scale()`](dot-pooled_scale.md), [`.study_scales()`](dot-study_scales.md) |
| Referred to by | none |
| Name also occurs in | `.blup_draws()`, `.chart_funnel_bands()`, `.chart_regplot()`, `.conditional_effect_moments()`, `.conditioned_effects()`, `.count_scores()`, `.effect_draws()`, `.effect_law()`, `.fitted_cluster_effects()`, `.fitted_selection()`, `.fitted_sources()`, `.heterogeneity_split()`, `.loo_predictive_normal()`, `.mv_group_scores()`, `.normal_change()`, `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordered_joint_wu_zero_eval()`, `.ordered_share_chart_plan()`, `.ordered_shared_zero_log_ratio()`, `.ordinate_plan()`, `.prediction_scales()`, `.row_scale()`, `.sd_components()`, `.selection_cluster()`, `.selection_cluster_score()`, `.selection_deletion()`, `.selection_replication()`, `.selection_tilt()`, `.studentized()`, `.z_cluster_variance()`, `influence.brma()`, `log_lik.brma()`, `predict.brma()`, `residuals.brma()` |

## Model and estimand of the mean row SD

For `newdata = TRUE` the target in each draw is
$`n^{-1}\sum_i t_i`$ over the fitted rows, otherwise the individual SDs.

## Derivation

Take row means of the draw by row matrix from [`.study_scales()`](dot-study_scales.md)
after the exponential and any variance addition. For multivariate
prediction, [`.pooled_scale()`](dot-pooled_scale.md) averages each block's SD and design
columns before combining the block variances.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R`.
