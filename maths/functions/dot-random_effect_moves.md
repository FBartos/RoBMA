<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Study effects and the variance allocation

Declare which sampled contributions can move jointly with regression or variance
parameters.

| | |
| --- | --- |
| Function | `.random_effect_moves()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.effect_moves_supported()`](dot-effect_moves_supported.md), [`.free_parameter()`](dot-free_parameter.md), [`.paired_effect()`](dot-paired_effect.md), [`.sampled_effects()`](dot-sampled_effects.md) |
| Referred to by | [`.free_parameter()`](dot-free_parameter.md) |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of study effects and the variance allocation

For paired counts the coefficient of `theta` is the active SD in the full
contrast. For scalar clustered selection the study effect is $`\tau\sqrt B\,z_g`$ with $`z_g\sim N(0,1)`$. Conditional on it the Gaussian variance is
$`s_i^2+\tau^2 W`$ before selection. Here $`B,W`$ are the between and within
shares.

## Derivation

1. Check [`.effect_moves_supported()`](dot-effect_moves_supported.md) and use [`.free_parameter()`](dot-free_parameter.md) for independent
   continuous priors. A conditional Jeffreys SD does not enter the tree.
2. For [`.paired_effect()`](dot-paired_effect.md) use one group per pair and the sole leaf. For a single
   scalar selection model use the actual membership, `working$loading` and the
   between leaf, which is `mv$between` for a nested declaration.
3. The other leaf enters `prec` through the integrated variance. Its trade with
   the sampled leaf uses `working` only for proposal moments. The full fitted
   likelihood, including the reporting probabilities, enters the acceptance
   ratio.
4. For other retained blocks use [`.sampled_effects()`](dot-sampled_effects.md). Additional repetitions
   disable variance changes. Allow pairwise trades only when unit multipliers
   and the ownership of switches justify them. Reserve requested gate readouts.

## What must not change

Swapping the two leaves changes which SD multiplies the sampled innovation. Keep
the integrated variance separate and never apply the Gaussian trade to a count
likelihood.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-random-effect-moves.R` and `maths/checks/sampler-plan.py`
