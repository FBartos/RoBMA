<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Direct random effect coordinates

Check the parameterization assumed by the joint effect kernel.

| | |
| --- | --- |
| Function | `.effect_moves_supported()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | none |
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
2. Reject divided totals, joint inclusion priors, modifiers and aliases. The
   prior factorization or the recorded design columns used in the move would
   otherwise be insufficient.

## What must not change

Centering the fitted design is valid. Use its stored columns for every
direction, including factors and interactions.

## Decisions

None recorded

## Checks

`tests/testthat/test-random-effect-moves.R`
