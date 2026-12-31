<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observed intervals and forest overlays

Supplies the study and summary rows for both forest backends.

| | |
| --- | --- |
| Function | `.chart_forest()` in [R/plots-forest.R](../../R/plots-forest.R) |
| Refers to | [`.chart_probs()`](dot-chart_probs.md), [`.chart_quantile()`](dot-chart_quantile.md), [`.forest_mixture()`](dot-forest_mixture.md), [`pooled_effect.brma()`](pooled_effect.brma.md) |
| Referred to by | [`.forest_mixture()`](dot-forest_mixture.md) |
| Name also occurs in | `.chart_prepare()`, `as_metafor_forest.brma()` |

## Model and estimand of forest intervals

Use $`Y_i\sim N(\theta_i,s_i^2)`$ as the study reference, descriptive
for count estimates. For posterior draw $`d`$ let $`m_d`$ be the pooled
or single-design location. Summarize $`m_d`$ and optionally a new
true effect $`T_d\sim N(m_d,t_d^2)`$.

## Derivation

1. For lower probability $`p`$ from [`.chart_probs()`](dot-chart_probs.md), the pivot
   $`(Y_i-\theta_i)/s_i`$ gives `studies` limits $`y_i\pm\Phi^{-1}(1-p)s_i`$.
2. Use [`pooled_effect.brma()`](pooled_effect.brma.md) or terms at `newdata`. Compute the mean
   and empirical quantiles of `mu`. Pair it with `tau` from the pooled
   mixture or the new design SD, applying the same inclusion mask.
3. [`.chart_quantile()`](dot-chart_quantile.md) inverts the mixture at $`p,1-p`$ without sampling
   error. [`.forest_mixture()`](dot-forest_mixture.md) supplies the optional density. Transform
   estimates and endpoints after summarizing and reorder the endpoint pair.

## What must not change

Study SEs retain their original units and case powers do not rescale them.
Keep the single-row prediction distinct from the pooled summary.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
* `tests/testthat/test-plotting-core-migration.R`
* `tests/testthat/test-estimates.R`
