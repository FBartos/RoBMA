<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Study deviations in paired counts

Identify a scalar standardized effect for every observed pair.

| | |
| --- | --- |
| Function | `.paired_effect()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.count_graph()`](dot-count_graph.md), [`.effect_moves_supported()`](dot-effect_moves_supported.md) |
| Referred to by | [`.random_effect_moves()`](dot-random_effect_moves.md) |
| Name also occurs in | `.random_effect_moves()`, `.sampler_groups()` |

## Model and estimand of study deviations in paired counts

Conditional on the midpoint $`M_i`$ and $`\theta_i\sim N(0,1)`$, the two log
rates or log odds have predictors $`M_i\pm(\eta_i+\tau\theta_i)/2`$. The
posterior is that of [`.count_graph()`](dot-count_graph.md) with both arms included.

## Derivation

1. For unclustered counts with [`.effect_moves_supported()`](dot-effect_moves_supported.md), the loading is the
   gated `tau`. At positive loading a change $`X_i d`$ is canceled by
   $`-X_i d/\tau`$ in the corresponding `theta`.
2. A nonunit weight also contributes the marginal pair density raised to
   $`w_i-1`$. This depends on the original predictor and SD even when the
   sampled contrast stays fixed. Exclude such rows from this joint update by
   retaining the ordinary sampler for the entire fit.
3. Require the automatic policy, a free SD and declared deviations. With the
   gate closed the loading is zero and the inverse move is skipped.

## What must not change

Do not move a midpoint or use the half contrast as the loading.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-random-effect-moves.R` and
`tests/testthat/test-count-weights.R`
