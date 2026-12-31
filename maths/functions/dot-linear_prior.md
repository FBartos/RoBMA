<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior law of a reported contrast

Projects location, scale and marginal contrast rows for [`.prior_request()`](dot-prior_request.md).

| | |
| --- | --- |
| Function | `.linear_prior()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.dynamic_prior()`](dot-dynamic_prior.md), [`.prior_request()`](dot-prior_request.md), [`.project_shrinkage()`](dot-project_shrinkage.md), [`.total_division()`](dot-total_division.md) |
| Referred to by | [`.dynamic_prior()`](dot-dynamic_prior.md), [`.prior_request()`](dot-prior_request.md), [`.project_shrinkage()`](dot-project_shrinkage.md) |
| Name also occurs in | `.fmt_scale_prior_lines()`, `.prior_request()` |

## Model and estimand of a linear prior projection

Given fitted coefficients $`\beta`$ with their joint declared prior,
the quantity in row $`w^\top`$ of `W` is $`Y=w^\top\beta`$.
For conditional display use the selected term event $`E`$. The
distribution includes both $`P(Y=y\mid E)`$ and a continuous part.

## Derivation

1. Drop zero weights. An empty contrast is a point at zero. For a single
   coordinate, `BayesTools::bt_components()` expands its law. Multiply
   component masses by the owning gate's alternative or null probabilities
   $`\pi,1-\pi`$, or use the alternative alone on inclusion. Retain the
   signed weight as the component multiplier.
2. Within an independent normal or point component the contrast has
   mean $`\sum_j w_j\mu_j`$ and variance $`\sum_j w_j^2\sigma_j^2`$.
   Use a point if variance is zero. For general ordinary contrasts pass
   `active`, model, conditioning flag and event to `BayesTools::bt_linear_law()`
   for component means, SDs and probabilities. For one structured unit
   use its joint law under each gate, including [`.project_shrinkage()`](dot-project_shrinkage.md).
3. For ordered increments $`\beta_j=T U_j`$ the contrast is
   $`T\sum_j w_j U_j`$. If this factor is constant,
   `BayesTools::bt_ordered_contrast()` takes the unit and weights to
   obtain it. Otherwise retain the joint law of total and fractions.
4. For a joint ordered projection `BayesTools::bt_linear_partition()`
   receives model, active weights and event, no cuts and separate atoms
   evaluated at the same weights. Sum coincident atom probabilities.
   Let `cont_mass` $`=p_c=1-\sum_y P(Y=y\mid E)`$. The remaining law uses
   `BayesTools::bt_continuous_support()`, `BayesTools::bt_linear_probability()`
   at zero to detect a pole and `BayesTools::bt_linear_density()` at each
   evaluation point divided by $`p_c`$. Restore this weight in the plot.
   Coordinates of a divided total ([`.total_division()`](dot-total_division.md)) use the same calls.
5. Where a coefficient contribution has a random multiplier use
   [`.dynamic_prior()`](dot-dynamic_prior.md) with the original contribution weights.

## What must not change

Keep the design coding and dependence within each unit. A common gate enters
only once. The continuous curve and the atoms together have mass one.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-joint-priors.R`
* `tests/testthat/test-ordered-levels.R`
