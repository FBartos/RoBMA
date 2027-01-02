<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Priors of a shared scale and variance fraction

Combines the SD, scale predictors and allocation laws for a common scale.

| | |
| --- | --- |
| Function | `.attach_variance()` in [R/variance.R](../../R/variance.R) |
| Refers to | [`.scalar_mixture()`](dot-scalar_mixture.md) |
| Referred to by | [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the two-component allocation

For total SD $`t`$, the two variance scales are
$`t^2(1-\rho)`$ and $`t^2\rho`$. The default share is
$`\rho\sim\mathrm{Beta}(1,1)`$ without a null. For clusters
the second component is between clusters.

## Derivation

1. Attach the slope laws to the SD intercept. Under averaging the
   intercept keeps its null of zero heterogeneity, in which the slopes have no effect. An intercept
   stated in `prior_scale` is the whole prior and has only the nulls that it states.
   A known covariance with no random block fixes `tau` at zero.
2. Attach the share `rho` for clusters or the simple two-block
   plan. `.split_spike()` separates a single-model spike and
   [`.scalar_mixture()`](dot-scalar_mixture.md) combines averaged alternatives at unit
   multiplier. A sole null becomes the law of every model.
3. Append the laws of declared component and coefficient splits.
   Their own weights replace the simple allocation where applicable.

## Decisions

None recorded

## Checks

`tests/testthat/test-model-resolution.R` and `tests/testthat/test-jeffreys.R`.
