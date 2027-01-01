<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prediction by design and conditioning depth

Constructs location, scale, latent and response samples for `predict()`.

| | |
| --- | --- |
| Function | `predict.brma()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.count_response()`](dot-count_response.md), [`.effect_draws()`](dot-effect_draws.md), [`.estimate_rows()`](dot-estimate_rows.md), [`.linked_effects()`](dot-linked_effects.md), [`.pooled_scale()`](dot-pooled_scale.md), [`.prediction_random()`](dot-prediction_random.md), [`.selected_prediction()`](dot-selected_prediction.md), [`.selection_predict()`](dot-selection_predict.md) |
| Referred to by | [`.count_response()`](dot-count_response.md) |
| Name also occurs in | none |

## Model and estimand of posterior prediction

For each posterior draw let $`\theta=X\beta+b+u`$ with centered
Gaussian random contribution $`u`$ and optional signed PET or PEESE
offset $`b`$. Gaussian observations add $`e\sim N(0,V)`$ independently
before selection. `terms` gives the fixed location. For random formulas
`terms.scale` gives component SDs and `scale` the square root of the
summed variances. `estimate` draws $`\theta`$. A `response` gives a
Gaussian observation or the corrected effect estimator from
[`.count_response()`](dot-count_response.md), with paired counts for `as_measure = FALSE`.

## Derivation

**Step 1.** Evaluate `BayesTools::bt_formula_at()` on the fit and target design.
Unadjusted prediction includes applicable offsets using the target SE.
`location` gives the fixed part, fitted cluster draws or fitted
effects of [`.effect_draws()`](dot-effect_draws.md) by depth.

**Step 2.** The depth decides first. Marginal depth, the default, draws new
random effects for all rows, shared by equal labels, with and without
`newdata`. Cluster depth can keep the cluster effects and estimate depth
all effects of a random formula. Declared depth is the deepest one with
labels, from `.declared_depth()`. In `newdata` the labels then decide: a
fitted group keeps its effect, drawn by [`.linked_effects()`](dot-linked_effects.md) or from the
fitted clusters. `NA` or a missing grouping column gives an independent
new group per row and any other label one new group for its rows, named in a warning.
For a cluster model the contribution is

```math
u_i=\tau_i[\sqrt{\rho}\gamma_{g_i}+\sqrt{1-\rho}\epsilon_i],
```

with independent standard normals. Cluster depth keeps the fitted
$`\gamma`$ and draws a new $`\epsilon`$. Estimate depth uses `.true_draws()`.
For random formulas draw jointly with [`.prediction_random()`](dot-prediction_random.md).

**Step 3.** With `newdata = TRUE` average locations and use pooled components
or the projected total from [`.pooled_scale()`](dot-pooled_scale.md). A fresh cluster location
uses $`\sqrt{\rho}`$ times that SD. Responses and unadjusted selected
estimates require individual rows.

**Step 4.** Gaussian replication adds fresh error with covariance `V` or `V_new`.
Unadjusted selection uses [`.selection_predict()`](dot-selection_predict.md) or [`.selected_prediction()`](dot-selected_prediction.md).
Transform each effect. With `conditional = TRUE`, [`.estimate_rows()`](dot-estimate_rows.md)
filters joint draws by location inclusion, heterogeneity for total SD
or component events for separate SDs.

## What must not change

Design identity, conditioning depth and model inclusion are separate. The
fitted rows as `newdata` have the law of `newdata = NULL` at every depth.
Preserve full sampling dependence and original response variance.

## Decisions

2026-12-31-groups-in-new-data, 2026-12-31-conditioning-depth-before-labels,
2027-01-01-unknown-labels-are-new-groups

## Checks

* `tests/testthat/test-prediction-groups.R`
* `tests/testthat/test-prediction-parity.R`
* `tests/testthat/test-selection-predictions.R`
