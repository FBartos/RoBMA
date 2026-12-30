<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random design and marginal SDs

Builds covariance terms for scale prediction and [`.prediction_random()`](dot-prediction_random.md).

| | |
| --- | --- |
| Function | `.prediction_geometry()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.prediction_random()`](dot-prediction_random.md) |
| Referred to by | [`.prediction_random()`](dot-prediction_random.md), [`predict.brma()`](predict.brma.md) |
| Name also occurs in | `.prediction_draws()`, `.prediction_variances()`, `.selection_for_prediction()` |

## Model and estimand of predictive random covariance

For a block, coefficients in groups $`g,h`$ are jointly Gaussian with
cross covariance $`R_{gh}G`$. Their row contributions are $`u_i=t_i z_i^Tb_{g_i}`$.
Scale prediction returns the square root of the diagonal of the sum
of the requested independent block covariances.

## Derivation

**Step 1.** Map grouping tuples to `group`. Form `R` from group identity or the
declared covariance. Obtain `Z` from `BayesTools::bt_design_at()`
on the fitted design and new rows, or select fitted indicator columns.

**Step 2.** Expand $`C_{ik}=t_i t_k R_{g_i g_k}z_i^TGz_k`$. Each unique pair
$`l\le r`$ contributes a `kernel`

```math
K_{lr,ik}=R_{g_i g_k}(z_{il}z_{kr}+1\{l\ne r\}z_{ir}z_{kl}).
```

**Step 3.** Multiply the kernel diagonals by their `weights`, then by `sd`
squared. Sum over group members before taking roots. Component
outputs condition on their own active block union.

## What must not change

Keep both cross terms and the fitted pair order. Allocation enters
once, via weights or the component scales. Keep known group diagonals.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prediction-parity.R`
