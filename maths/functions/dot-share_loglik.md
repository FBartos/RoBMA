<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional density of a share that changes the scale regression

| | |
| --- | --- |
| Function | `.share_loglik()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.total_division()`](dot-total_division.md) |
| Referred to by | none |
| Name also occurs in | `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordered_joint_wu_zero_eval()`, `.ordered_share_chart_plan()`, `.ordered_shared_zero_log_ratio()`, `.row_pure_gaussian_info()` |

## Model and estimand of a moved share with a divided total

A share of an ordered factor in the scale regression changes the slopes $`\gamma`$ and
the SDs of the estimates. If [`.total_division()`](dot-total_division.md) applies, it changes $`c(\gamma)`$ and
so the prior of $`(\beta,\tau)`$ given $`\gamma`$ as well.

## Derivation

1. The posterior of the share given the other fitted parameters is proportional to its
   prior times the likelihood times $`p(\beta,\tau\mid\gamma)`$, which is
   `BayesTools::bt_total_budget_density()` at the unit variance of the new slopes.
2. The new slopes solve $`X\gamma=\log(\tau_i/\tau)`$. The unit variance depends
   on $`X\gamma`$ alone, so that any solution serves.

## What must not change

Hold $`\beta`$ and $`\tau`$ fixed. The total heterogeneity then changes.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-heterogeneity.R`
