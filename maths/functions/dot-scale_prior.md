<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Displayed law of an SD or log SD intercept

Supplies component and common scale priors to [`.prior_request()`](dot-prior_request.md) and [`.random_prior()`](dot-random_prior.md).

| | |
| --- | --- |
| Function | `.scale_prior()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.prior_request()`](dot-prior_request.md), [`.random_prior()`](dot-random_prior.md), [`.scale_shift_law_prob()`](dot-scale_shift_law_prob.md) |
| Referred to by | [`.prior_request()`](dot-prior_request.md), [`.random_prior()`](dot-random_prior.md) |
| Name also occurs in | `.block_prior()`, `.fmt_scale_prior_lines()`, `.prior_request()`, `.random_prior()` |

## Model and estimand of the prior at the scale origin

With root SD $`T`$ and slope contrast $`S=w^\top\beta`$, the target
is $`T e^S`$ or, conditional on $`T>0`$, $`\log T+S`$.
The fitted origin has $`S=0`$, and so has the label `tau` for both values of
`standardized`.

## Derivation

1. Obtain the gated root law with `.coordinate_prior()`. For the original
   origin pass the slope row from `.scale_origin()` and model to
   `BayesTools::bt_linear_law()` without requiring slope inclusion.
2. Cross each root component with each normal slope component of
   `center` $`\mu`$ and `width` $`\sigma`$, multiplying their masses.
   Fixed shifts multiply by $`e^\mu`$ or add $`\mu`$ after logging.
   A positive point or untruncated lognormal root gives a normal log
   intercept with summed means and variances, as in [`.scale_shift_law_prob()`](dot-scale_shift_law_prob.md).
3. For other continuous roots retain that integral. On log units evaluate
   $`f_{\log Y}(z)=e^z f_Y(e^z)`$. Drop zero atoms only on log units
   and divide retained masses by their sum.

## What must not change

Only the root gate is conditioned here. An all-zero prior has no log intercept.

## Decisions

* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-astra-final-fixes.R`
* `tests/testthat/test-prior-display.R`
