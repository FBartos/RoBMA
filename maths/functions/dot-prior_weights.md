<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Pointwise prior band for the weight function

Summarizes [`.prior_weight_components()`](dot-prior_weight_components.md) for prior displays.

| | |
| --- | --- |
| Function | `.prior_weights()` in [R/prior-weights.R](../../R/prior-weights.R) |
| Refers to | [`.prior_weight_components()`](dot-prior_weight_components.md), [`.weight_expectation()`](dot-weight_expectation.md) |
| Referred to by | [`.prior_request()`](dot-prior_request.md), [`.prior_weight_components()`](dot-prior_weight_components.md), [`.weight_expectation()`](dot-weight_expectation.md) |
| Name also occurs in | `.prior_request()` |

## Model and estimand of pointwise weight summaries

For each interval let $`F=\sum_j a_j F_j`$ be the marginal prior
CDF after any branch conditioning. Return its mean and central
95% interval with endpoints $`Q(.025),Q(.975)`$, where
$`Q(p)=\inf\{w\ge0:F(w)\ge p\}`$.

## Derivation

1. By total expectation `y` is the sum of `mass` times the component
   means from [`.weight_expectation()`](dot-weight_expectation.md).
2. Each CDF reaches $`p`$ by the largest component quantile. Set
   `right` to that maximum using BayesTools `bt_quantile()` on each
   base law at $`p`$, exponentiating for log weights.
3. Bisect from zero. Evaluate BayesTools `bt_cdf()` at `mid` for direct
   weights and at $`\log(\mathrm{mid})`$ for log weights. Move `right`
   down when the weighted CDF reaches $`p`$ and return it after 65 steps.

## What must not change

Invert the mixture CDF including atoms. The interval is pointwise across bins.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-prior-display.R`
