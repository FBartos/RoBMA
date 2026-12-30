<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# No publication bias

Declares a branch for [`.bias_plan()`](dot-bias_plan.md).

| | |
| --- | --- |
| Function | `prior_none()` in [R/bias.R](../../R/bias.R) |
| Refers to | [`.bias_plan()`](dot-bias_plan.md) |
| Referred to by | none |
| Name also occurs in | `.resolve()` |

## Model and estimand of the no-bias branch

For Gaussian observations with baseline means $`\mu_i`$, set both
bias slopes to zero and the publication weight to one. Thus
$`m_i=\mu_i`$ and $`H(y)/E[H(Y)]=1`$ for every outcome.
`.mechanism()` stores this choice as `none` with its relative mass.

## Decisions

None recorded

## Checks

* `tests/testthat/test-bias-model-jumps.R`
