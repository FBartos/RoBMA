<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior draws of the fitted random effects

Supplies the effects of the fitted rows for `blup()`, `true_effects()` and `ranef()`.

| | |
| --- | --- |
| Function | `.effect_draws()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.blup_draws()`](dot-blup_draws.md), [`.mv_random_shifts()`](dot-mv_random_shifts.md), [`.reconstruct_selection()`](dot-reconstruct_selection.md) |
| Referred to by | [`.blup_draws()`](dot-blup_draws.md), [`.mv_random_shifts()`](dot-mv_random_shifts.md), [`predict.brma()`](predict.brma.md), [`ranef.brma()`](ranef.brma.md) |
| Name also occurs in | `blup.brma()`, `predict.brma()`, `ranef.brma()` |

## Model and estimand of fitted effects

In $`y=m+\sum_j u_j+e`$ the target is the joint posterior of the
contributions $`u_j`$ at the fitted rows and of the true effects
$`m+\sum_j u_j`$. It mixes the conditional law of $`u`$ given $`y`$
and the parameters over the posterior draws of the parameters. The
conditional means of [`.blup_draws()`](dot-blup_draws.md) have the same expectation, but omit
the conditional variance.

## Derivation

1. Effects that the model samples enter as sampled. Models with `cluster` or
   without random formulas take the sampled cluster part from
   `.cluster_location()` and draw the rest by `.true_draws()`.
2. Random formulas draw all blocks jointly by [`.mv_random_shifts()`](dot-mv_random_shifts.md), and models
   with other selection settings by [`.reconstruct_selection()`](dot-reconstruct_selection.md). There the
   selection probabilities cancel given $`y`$.
3. A fixed random number stream gives the same draws in every call, so that
   `blup()` is the fixed location plus the sum of `ranef()` in each draw.

## What must not change

Draw the blocks jointly. Their errors are correlated given the estimates, so
the sum of separate draws would have the wrong variance.

## Decisions

2026-12-31-full-uncertainty-of-random-effects

## Checks

* `tests/testthat/test-effect-draws.R`
