<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fitted and extrapolated z curves

Computes density draws and pointwise summaries for z plot lines.

| | |
| --- | --- |
| Function | `.z_slices()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | [`.chart_hd()`](dot-chart_hd.md), [`.selection_z_density()`](dot-selection_z_density.md), [`.z_cluster()`](dot-z_cluster.md), [`.z_conducted()`](dot-z_conducted.md), [`.z_population()`](dot-z_population.md), [`as_zplot.brma()`](as_zplot.brma.md) |
| Referred to by | [`.selection_z_density()`](dot-selection_z_density.md), [`.z_conducted()`](dot-z_conducted.md), [`rm_z_slices()`](rm_z_slices.md) |
| Name also occurs in | `.chart_zlines()` |

## Model and estimand of z density ordinates

At each grid value $`z`$ and posterior draw the curve is the arithmetic
mean of the row densities or extrapolated intensities. For joint
selection at fixed retained context the selected row density is

```math
f_i(z)\frac{E[W(Y)\mid Z_i=z]}{E[W(Y)]}.
```

Here $`f_i`$ is the preselection density and $`W`$ uses the entire
publication event. Average normalized densities over retained contexts.

## Derivation

1. Integrate the weighted joint law over the other outcomes.
   [`.selection_z_density()`](dot-selection_z_density.md) retains correlated siblings and any
   best-result competition. Conditional scalar selection uses
   `.z_conditional_selected()` and fresh retained clusters use [`.z_cluster()`](dot-z_cluster.md).
   At estimate depth both reconstruct integrated truth and replicate
   with the original sampling variance, whatever the likelihood weights.
2. Otherwise `C_rm_z_slices` averages normal densities from
   [`.z_population()`](dot-z_population.md) times `inverse` and, on eligible fitted rows,
   the bin weights. Compare signed z with each cut. At equality
   use the requested side or the branch's reflected boundary rule.
3. Extrapolation removes numerator weights. Marginal depth of a general selection plan uses [`.z_conducted()`](dot-z_conducted.md).
   Conditional targets of [`as_zplot.brma()`](as_zplot.brma.md) also omit inverse weights. `.chart_zlines()`
   takes column means and [`.chart_hd()`](dot-chart_hd.md) limits over posterior rows.

## What must not change

Preserve both one-sided limits. Conditional selection must normalize
before averaging over latent uncertainty. Marginal extrapolation can
integrate to more than one.

## Decisions

None recorded

## Checks

* `tests/testthat/test-zplot.R`
* `tests/testthat/test-milestone7-zplot.R`
* `tests/testthat/test-zplot-conditioning.R`
