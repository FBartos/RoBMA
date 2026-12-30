<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Working interval for a projected prior

Chooses the source grid for [`.prior_density_parts()`](dot-prior_density_parts.md).

| | |
| --- | --- |
| Function | `.curve_range()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.integrated_values()`](dot-integrated_values.md), [`.prior_density_parts()`](dot-prior_density_parts.md) |
| Referred to by | [`.prior_density_parts()`](dot-prior_density_parts.md) |
| Name also occurs in | `.prior_density_parts()` |

## Model and estimand of prior display limits

For a continuous component with CDF $`F`$, use quantiles
$`Q(p)=\inf\{x:F(x)\ge p\}`$ or finite bounds to place a plotting
interval. A common probability coverage for all such intervals is
Not stated. These are numerical limits for drawing the law.

## Derivation

1. For a declared law use `BayesTools::bt_law_range()` with coverage
   0.999 and tail IQR factor four, extending to nearby finite regular
   endpoints. Transform mapped limits and sort. For bounded fractions
   and rotations step inside the endpoints by 0.001.
2. For a joint linear prior subtract lower atoms from the strict lower
   probability supplied by `BayesTools::bt_linear_partition()` at each
   cut for the same contrast and event. Divide by continuous mass.
   Solve for probabilities 0.001 and 0.999 and prefer finite endpoints
   with resolved `BayesTools::bt_linear_density()`.
3. For node mixtures bracket using the component quantiles at 0.001
   and 0.999 and invert [`.integrated_values()`](dot-integrated_values.md) at 0.01 and 0.99.
4. For a shifted SD multiply corresponding root and lognormal quantiles.
   For an allocated SD use the upper root quantile and multiply the lower
   root quantile by a low square-root fraction. Use beta or reversed gamma
   quantiles for a reduction, otherwise the product of individual 0.01
   quantiles. `BayesTools::bt_quantile()` supplies root quantiles.

## What must not change

Products of marginal quantiles are grid guides. They need not be quantiles
of the product and must never truncate the prior.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-explicit-sd.R`
