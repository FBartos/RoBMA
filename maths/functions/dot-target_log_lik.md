<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint likelihood in the fitted coordinates

`.joint_log_lik()` constructs the location and scales for a draw matrix.

| | |
| --- | --- |
| Function | `.target_log_lik()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.mv_terms()`](dot-mv_terms.md), [`.normal_log_rows()`](dot-normal_log_rows.md), [`.pair_log_rows()`](dot-pair_log_rows.md), [`.selection_joint()`](dot-selection_joint.md), [`.study_scales()`](dot-study_scales.md) |
| Referred to by | [`.conditional_loglik()`](dot-conditional_loglik.md) |
| Name also occurs in | `.conditional_loglik()`, `.joint_log_lik()` |

## Model and estimand of the fitted joint factor

For global parameters and retained latent coordinates $`t`$, evaluate
$`\log L(y\mid t)`$ including data constants and any case powers.
Coordinates integrated in the fitted observation law stay integrated here.

## Derivation

1. `BayesTools::bt_contributions()` maps `model` and `draws` to coefficients.
   Multiply by the transposed design and pair with [`.study_scales()`](dot-study_scales.md).
2. For independent factors given $`t`$, sum [`.pair_log_rows()`](dot-pair_log_rows.md) or
   [`.normal_log_rows()`](dot-normal_log_rows.md). For correlated Gaussian data use [`.mv_terms()`](dot-mv_terms.md)
   on the joint scale. For a reporting plan use [`.selection_joint()`](dot-selection_joint.md),
   restricting to `blocks` only for a requested partial evaluation.

## What must not change

Deletion conditionals do not multiply to the joint likelihood.

## Decisions

None recorded

## Checks

`tests/testthat/test-evidence.R`
