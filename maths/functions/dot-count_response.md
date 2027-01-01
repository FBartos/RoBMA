<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Two-arm response prediction

Simulates arm counts or their effect estimators for [`predict.brma()`](predict.brma.md).

| | |
| --- | --- |
| Function | `.count_response()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`predict.brma()`](predict.brma.md) |
| Referred to by | [`predict.brma()`](predict.brma.md) |
| Name also occurs in | `.prediction_draws()` |

## Model and estimand of count replications

For effect $`\theta`$ and shared midpoint $`\eta`$ set
$`\eta_1=\eta+\theta/2`$, $`\eta_2=\eta-\theta/2`$.
Conditional arms are independent binomials with sizes $`n_j`$ and
probabilities $`\mathrm{logit}^{-1}(\eta_j)`$, or Poissons with
means $`n_j\exp(\eta_j)`$ for exposures $`n_j`$.

## Derivation

1. Use posterior `pi` or `phi` at estimate depth. Otherwise pass the
   midpoint prior and `S*K` to `BayesTools::bt_rng()`. Apply the logit
   to the binomial midpoint only. Simulate `x1` and `x2`.
2. Return both counts or subtract the second arm statistic from the
   first. For binomial data use $`\log[(x_j+c)/(n_j-x_j+c)]`$ with
   $`c=1/2`$ if any cell is zero and zero otherwise. For Poisson data
   use $`\log[(x_j+c)/n_j]`$ with $`c=1/2`$ if either count is zero.

## What must not change

Use the same midpoint and correction for both arms. New midpoint
draws make marginal and cluster predictions partly prior predictive.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prediction-parity.R`
