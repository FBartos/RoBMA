<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prediction by design and conditioning depth

Constructs location, scale, latent and response samples for `predict()`.

| | |
| --- | --- |
| Function | `predict.brma()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.count_response()`](dot-count_response.md), [`.estimate_rows()`](dot-estimate_rows.md), [`.pooled_scale()`](dot-pooled_scale.md), [`.prediction_geometry()`](dot-prediction_geometry.md), [`.prediction_random()`](dot-prediction_random.md), [`.selected_prediction()`](dot-selected_prediction.md), [`.selection_predict()`](dot-selection_predict.md) |
| Referred to by | [`.count_response()`](dot-count_response.md) |
| Name also occurs in | none |

## Model and estimand of posterior prediction

For each posterior draw let $`\theta=X\beta+b+u`$ with centered
Gaussian random contribution $`u`$ and optional signed PET or PEESE
offset $`b`$. Gaussian observations add $`e\sim N(0,V)`$ independently
before any selection. Count outcomes follow [`.count_response()`](dot-count_response.md).
Terms return the fixed part. Scale returns random SDs. Estimate and
response return draws of $`\theta`$ and $`Y`$, respectively.

## Derivation

**Step 1.** Evaluate `BayesTools::bt_formula_at()` on the fit and target design.
Unadjusted prediction includes applicable offsets using the target SE.
Location returns the fixed part, fitted cluster draws or estimate
BLUPs according to depth. Scale uses [`.prediction_geometry()`](dot-prediction_geometry.md).

**Step 2.** Marginal prediction generates new random effects. For a cluster model
the contribution is

```math
u_i=\tau_i[\sqrt{\rho}\gamma_{g_i}+\sqrt{1-\rho}\epsilon_i]
```

with independent standard normals. Cluster depth keeps the fitted
$`\gamma`$ and draws a new $`\epsilon`$. Estimate depth uses `.true_draws()`.
For random formulas draw jointly with [`.prediction_random()`](dot-prediction_random.md).

**Step 3.** For pooled rows use `rowMeans` of locations and [`.pooled_scale()`](dot-pooled_scale.md).
A new cluster location uses only $`\sqrt{\rho}`$ times that SD.
For individual responses add fresh noise with covariance `V`.
Unadjusted selection uses [`.selection_predict()`](dot-selection_predict.md) or [`.selected_prediction()`](dot-selected_prediction.md).

**Step 4.** Transform effect draws individually and apply `keep` from [`.estimate_rows()`](dot-estimate_rows.md).
Scale uses heterogeneity inclusion, or component events for separate SDs.

## What must not change

Design identity, conditioning depth and model inclusion are separate.
Preserve full sampling dependence and original response variance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prediction-parity.R`
* `tests/testthat/test-selection-predictions.R`
