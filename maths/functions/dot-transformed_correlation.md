<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Correlation coordinates and defined draws

Checks whether a fitted correlation represents the requested axes.

| | |
| --- | --- |
| Function | `.transformed_correlation()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.scalar_target()`](dot-scalar_target.md) |
| Referred to by | none |
| Name also occurs in | `.target()`, `hypothesis_quantities.brma()` |

## Model and estimand of a random coefficient correlation

For random coefficients with covariance $`G`$, a change of basis
$`B`$ gives covariance $`H=BGB^\top`$. The correlation of axes
$`i,j`$ is $`H_{ij}/\sqrt{H_{ii}H_{jj}}`$ where both variances
are positive. A variance allocation called `rho` instead describes a
fraction of a positive total.

## Derivation

1. In a two-axis unrestricted block, positive diagonal rescalings cancel
   in the ratio. An off-diagonal entry in the principal part of
   the map to original units mixes coordinates. Flag this case for `.target()`.
   A separate derived intercept does not change the original slope axes.
2. `.axis_correlation_event()` intersects `.root_positive_event()`
   masks for the two axes of an unrestricted pair, following `sd_index`
   for shared SDs. With no identified pair it checks all axes.
   For a shared structured parameter it uses the union of positive axes.
3. `.structured_correlation_event()` otherwise checks the component
   root or `.tau_positive_event()`. For a two-block allocation,
   `.correlation_defined()` requires positive total SD and all declared
   switches on. The cluster inclusion condition is supplied separately
   by `.cluster_allocation_event()`.

## What must not change

Use declared zero branches. A correlation outside its domain has no
value. Nonlinear tests in original units go through [`.scalar_target()`](dot-scalar_target.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-hypothesis-allocations.R`
