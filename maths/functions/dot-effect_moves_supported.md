<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Direct random effect coordinates

Check the parameterization assumed by the joint effect kernel.

| | |
| --- | --- |
| Function | `.effect_moves_supported()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.variance_tree()`](dot-variance_tree.md) |
| Referred to by | [`.paired_effect()`](dot-paired_effect.md), [`.random_effect_moves()`](dot-random_effect_moves.md) |
| Name also occurs in | `.paired_effect()`, `.random_effect_moves()` |

## Model and estimand of direct random effect coordinates

Given standard normal innovations $`z`$, moving a fixed coefficient by $`d`$
requires an opposite shift of the random contribution to the linear predictor.
An inverse rescaling assumes a common SD independent of the prior of the
coefficients.

## Derivation

1. Exclude physical random charts and row or component scales. The proposed
   scalar variance change would not describe those loadings.
2. A divided total makes the residual SD a function of the total and its
   shares. It has no free `tau` site, so [`.variance_tree()`](dot-variance_tree.md) cannot
   rescale effects or trade variances. At constant unit variance the intercept
   can still move against retained effects at fixed loadings, and so can a
   correlation, which then changes only the covariance factor. A covariance
   change must not also change the residual SD through `unit_variance`.
3. Exclude joint inclusion priors, modifiers and aliases. The independent
   gate odds or the recorded design columns would otherwise be insufficient.

## What must not change

Centering the fitted design is valid. Use its stored columns for every
direction, including factors and interactions.

## Decisions

None recorded

## Checks

`tests/testthat/test-random-effect-moves.R`
