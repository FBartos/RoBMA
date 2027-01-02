<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Retained multivariate selection effects

Map the retained sources to independent innovation coordinates.

| | |
| --- | --- |
| Function | `.sampled_effects()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | none |
| Referred to by | [`.average_layout()`](dot-average_layout.md), [`.random_effect_moves()`](dot-random_effect_moves.md) |
| Name also occurs in | `.average_layout()`, `.random_effect_moves()` |

## Model and estimand of retained multivariate selection effects

For block $`j`$, the fitted contribution is a row of the random design times
the realized group coefficients. Standard normal innovations are transformed by
the given group and coefficient factors and scalar loading. The conditional
selection likelihood depends on this contribution.

## Derivation

1. Read the stored indices by group and coefficient. Supply `Z` and `contextLC`
   for local slopes, or a column of ones and `retScale` for group intercepts.
2. Include covariance parameters only when free. Match the retained source to
   its own leaf and optional switch.
3. For `.selection_repeated()` omit the estimate-level effect. Other repetitions
   use the predictor before adding that effect, so preserving the first
   predictor would not preserve them all.

## What must not change

Keep group factors and coefficient correlations. An integrated source has no
innovation to declare.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-random-effect-moves.R` and
`tests/testthat/test-selection-weights.R`
