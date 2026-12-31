<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reconstruction after publication

Recovers fitted and simulated truth or individual block means after observing the response.

| | |
| --- | --- |
| Function | `.reconstruct_selection()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.conditional_effect_moments()`](dot-conditional_effect_moments.md), [`.gaussian_update()`](dot-gaussian_update.md) |
| Referred to by | [`.blup_draws()`](dot-blup_draws.md), [`.conditional_effect_moments()`](dot-conditional_effect_moments.md), [`.selection_predict()`](dot-selection_predict.md), [`rm_mv_block_score()`](rm_mv_block_score.md), [`rm_mv_cond_moments()`](rm_mv_cond_moments.md) |
| Name also occurs in | `.fitted_selection()`, `.selection_predict()`, `.selection_replication()` |

## Model and estimand of selection reconstruction

Condition on a posterior row and retained sources. Let $`u\sim N(0,G)`$
be the sum of integrated effects and $`y=c+u+e`$ with independent
sampling error $`e\sim N(0,V)`$. Selection weights the joint law by
$`W(y)/E[W(Y)]`$. The target is the law of the truth given $`y`$.

## Derivation

1. At fixed $`y`$ both weight and normalizer cancel from the conditional
   ratio. Form `residual` $`r=y-c`$ using `frame`'s observed location.
   A retained sampling error is already in $`c`$, so the missing total
   is exactly $`r`$. Otherwise fitted powered rows use the normalized
   augmentation of [`.conditional_effect_moments()`](dot-conditional_effect_moments.md) with $`V_{ii}/w_i`$.
2. For $`G=\sum G_j`$, the mean contribution of integrated block $`j`$ is
   $`G_j(G+V)^{-1}r`$. Add retained parts unchanged. The compiled scores
   and moments use this same system on active rows. For the total
   use [`.gaussian_update()`](dot-gaussian_update.md) with `base` set to the requested bias scale.
3. For cluster prediction retain a sampled cluster or project only its
   covariance `C` against `N`, the remaining sampling and integrated
   estimate covariance. When `N` vanishes the residual fixes the cluster.

## What must not change

Keep the supplied posterior rows. Never select again when reconstructing
truth at a given response. Fresh sampling uses unpowered variance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-predictions.R`
* `tests/testthat/test-maths-prediction.R`
