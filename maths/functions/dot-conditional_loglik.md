<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Proposal-dependent part of the conditional target

Use the proposed predictors alongside the corresponding posterior rows.

| | |
| --- | --- |
| Function | `.conditional_loglik()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.target_log_lik()`](dot-target_log_lik.md) |
| Referred to by | [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md), [`.ordered_share_chart_plan()`](dot-ordered_share_chart_plan.md), [`.ordered_shared_zero_log_ratio()`](dot-ordered_shared_zero_log_ratio.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.row_pure_gaussian_info()`](dot-row_pure_gaussian_info.md), [`.scalar_plan()`](dot-scalar_plan.md) |
| Name also occurs in | `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordered_joint_wu_zero_eval()`, `.ordered_share_chart_plan()`, `.ordered_shared_zero_log_ratio()`, `.ordinate_plan()`, `.row_pure_gaussian_info()`, `.scalar_plan()` |

## Model and estimand of the likelihood in a conditional update

With remaining coordinates fixed, recover the change in log likelihood
and any change in the Jeffreys factor $`h`$ of the prior $`h/\tau`$.
The reference draw for each proposal is indexed by `rows`.

## Derivation

Evaluate [`.target_log_lik()`](dot-target_log_lik.md) at the proposal. For a full finite evaluation
with this prior add $`\log h_{\rm new}-\log h_{\rm old}`$ via
`.jeffreys_change()`. Subtracting the reference likelihood then gives the
required difference. Supplying non-`NULL` `blocks` suppresses the adjustment.
Only a selection plan restricts the likelihood to those blocks.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`
