<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Location on the fitted scale

Compute the fixed part before any publication or cluster effect.

| | |
| --- | --- |
| Function | `.location()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.blup_draws()`, `.chart_funnel_bands()`, `.chart_radial()`, `.conditional_effect_moments()`, `.conditioned_effects()`, `.count_scores()`, `.effect_draws()`, `.effect_law()`, `.fitted_cluster_effects()`, `.fitted_selection()`, `.fitted_sources()`, `.location_moments()`, `.loo_predictive_normal()`, `.mv_group_scores()`, `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordered_joint_wu_zero_eval()`, `.ordered_share_chart_plan()`, `.ordered_shared_zero_log_ratio()`, `.ordinate_plan()`, `.scalar_plan()`, `.selection_cluster()`, `.selection_cluster_score()`, `.selection_deletion()`, `.selection_tilt()`, `.studentized()`, `.z_population()`, `log_lik.brma()`, `pooled_effect.brma()`, `predict.brma()` |

## Model and estimand of the fixed location

For design row $`x_i`$ and physical coefficients $`\beta_s`$ at draw
$`s`$, the target is $`\mu_{si}=x_i^\top\beta_s`$.

## Derivation

Each draw already contains the coefficients selected by the gates.
`BayesTools::bt_contributions()` applies the model's multipliers to these
columns. Multiply the resulting rows by the transposed design.

## Decisions

None recorded

## Checks

`tests/testthat/test-prediction-parity.R`
