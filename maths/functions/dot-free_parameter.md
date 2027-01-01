<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Free parameters in the variance tree

Identify one directly sampled continuous parameter conditional on inclusion.

| | |
| --- | --- |
| Function | `.free_parameter()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.random_effect_moves()`](dot-random_effect_moves.md) |
| Referred to by | [`.random_effect_moves()`](dot-random_effect_moves.md) |
| Name also occurs in | `.declare_samplers()`, `.marginal_components()`, `.paired_effect()`, `.random_effect_moves()` |

## Model and estimand of free parameters in the variance tree

A coordinate may vary continuously in the active model. The total SD may have an
exact zero when absent. Other coordinates of this transformation must remain
present.

## Derivation

1. Match the declared ID to a unique site with a nonpoint law.
2. Check the gate and require any null to be a point at zero.
   [`.random_effect_moves()`](dot-random_effect_moves.md) checks prior dependence separately.

## What must not change

A deterministic SD or a nonzero null does not supply these coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-random-effect-moves.R`
