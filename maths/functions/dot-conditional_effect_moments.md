<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Latent uncertainty at fitted rows

Constructs fitted true effects and new estimates in fitted clusters for prediction.

| | |
| --- | --- |
| Function | `.conditional_effect_moments()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.gaussian_update()`](dot-gaussian_update.md), [`.reconstruct_selection()`](dot-reconstruct_selection.md) |
| Referred to by | [`.reconstruct_selection()`](dot-reconstruct_selection.md), [`.z_population()`](dot-z_population.md), [`rm_mv_cond_moments()`](rm_mv_cond_moments.md) |
| Name also occurs in | `.true_draws()`, `.z_population()` |

## Model and estimand of fitted truth

Given the posterior row and retained effects, write $`y_i=c_i+u_i+e_i`$
with independent $`u_i\sim N(0,h_i)`$ and sampling variance $`s_i^2`$.
Estimate depth conditions on the fitted observation. Cluster depth
predicts a fresh $`u_i`$ with the fitted cluster contribution retained.

## Derivation

**Step 1.** After retaining the cluster, `within` is $`\sqrt{h_i}`$. For
cluster depth return this variance around `center`. For fitted
counts use the sampled standardized effect times `within`.

**Step 2.** For Gaussian estimates, normalize
$`N(u_i;0,h_i)N(y_i;c_i+u_i,s_i^2)^{w_i}`$ over $`u_i`$.
With $`v_i=s_i^2/w_i`$ the exponent depends on $`u_i`$ through

```math
-\frac{h_i+v_i}{2h_i v_i}\left[u_i-\frac{h_i(y_i-c_i)}{h_i+v_i}\right]^2.
```

Thus `gain` is $`h_i/(h_i+v_i)`$ and remaining variance is
`gain` times $`v_i`$, also valid at $`h_i=0`$ by continuity.

**Step 3.** For known covariance use [`.gaussian_update()`](dot-gaussian_update.md) blockwise, its
scalar or shared-error form, or `C_rm_mv_cond_moments` for moments.
Selection uses [`.reconstruct_selection()`](dot-reconstruct_selection.md) or `.selection_cluster()`.
`.true_draws()` adds independent noise only for remaining variances.

## What must not change

Subtract the unadjusted center from observations. A conditional mean
alone omits latent posterior uncertainty.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prediction-parity.R`
* `tests/testthat/test-selection-predictions.R`
* `tests/testthat/test-maths-prediction.R`
