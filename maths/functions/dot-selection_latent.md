<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian auxiliary coordinates

Allocates standard normal sources for [`.selection_graph()`](dot-selection_graph.md).

| | |
| --- | --- |
| Function | `.selection_latent()` in [R/selection-plan.R](../../R/selection-plan.R) |
| Refers to | [`.selection_graph()`](dot-selection_graph.md), [`rm::sel::Event::sampling_error()`](rm__sel__Event__sampling_error.md) |
| Referred to by | [`.selection_graph()`](dot-selection_graph.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the auxiliary law

Use mutually independent innovations $`z_j\sim N(0,I_{d_j})`$ for
retained Gaussian effects. When sampling error is retained also use
two independent $`N(0,I_n)`$ vectors for [`Event::sampling_error()`](rm__sel__Event__sampling_error.md).

## Derivation

1. For a factor with $`d_j`$ columns, $`L_jz_j`$ has covariance
   $`L_jL_j^\top`$. Allocate one innovation per membership or group,
   one per group and retained coefficient for `coef_factor`, or one
   per row in the general representation.
2. Append `samplingContext` when required. For each coordinate request
   BayesTools `prior()` with normal mean zero and SD one. `fields`
   records its position in `laws`.

## What must not change

These coordinates have their own normalized priors. Their number does not determine the selection conditioning target.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-cache.R`
* `tests/testthat/test-selection-predictions.R`
