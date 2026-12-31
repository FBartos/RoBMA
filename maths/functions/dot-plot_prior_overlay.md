<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Matching prior overlays

Obtains prior series on the same coordinates as the posterior plots.

| | |
| --- | --- |
| Function | `.plot_prior_overlay()` in [R/plot-selectors.R](../../R/plot-selectors.R) |
| Refers to | [`.prior_density_parts()`](dot-prior_density_parts.md), [`.prior_panel()`](dot-prior_panel.md), [`.prior_weight_components()`](dot-prior_weight_components.md) |
| Referred to by | none |
| Name also occurs in | `.line_record()`, `.prepare_plot_impl()` |

## Model and estimand of prior plot distributions

For the prior on model and parameter $`(M,\theta)`$, plot the law
of $`h(M,\theta)`$ on the requested event $`A`$. For a reporting bin
this is a mixture over mutually exclusive bias branches.

## Derivation

1. With prior branch masses $`p_b`$, the bin law has CDF
   $`\sum_{b\in A}p_b F_b(x)/\sum_{b\in A}p_b`$ where $`F_b`$ is
   its branch CDF, including unit weights on inactive branches.
   [`.prior_weight_components()`](dot-prior_weight_components.md) supplies the pieces and
   [`.prior_density_parts()`](dot-prior_density_parts.md) evaluates each bin on the identity scale.
2. For other coordinates pass the conditional event choice, reporting
   basis, component and requested level indices to [`.prior_panel()`](dot-prior_panel.md).

## What must not change

Match p-value bins and factor levels exactly. Use prior branch
probabilities even when posterior occupancy differs.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
* `tests/testthat/test-plotting-core-migration.R`
