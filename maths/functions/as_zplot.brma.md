<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Discovery probability in the reference literature

Computes expected discovery rates for [`summary.zplot_brma()`](summary.zplot_brma.md).

| | |
| --- | --- |
| Function | `as_zplot.brma()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | [`.z_cluster()`](dot-z_cluster.md), [`.z_conducted()`](dot-z_conducted.md), [`.z_population()`](dot-z_population.md), [`summary.zplot_brma()`](summary.zplot_brma.md) |
| Referred to by | [`.z_conducted()`](dot-z_conducted.md), [`.z_slices()`](dot-z_slices.md), [`summary.zplot_brma()`](summary.zplot_brma.md) |
| Name also occurs in | none |

## Model and estimand of expected discovery

With threshold $`t>0`$, observed discoveries have $`|y_i/s_i|>t`$.
For each posterior draw let $`r_i`$ be the bias-removed reference
density or extrapolated intensity for estimate $`i`$. The estimand is

```math
D=\frac{\sum_i\int_{|z|>t}r_i(z)\,dz}{\sum_i\int r_i(z)\,dz}.
```

## Derivation

1. With [`.z_population()`](dot-z_population.md) compute the tail for each normal law,
   $`\Phi((-t-m_i)/s_i^*)+\Phi((m_i-t)/s_i^*)`$ for z mean $`m_i`$
   and z SD $`s_i^*`$. Marginal product selection of single estimates divides
   the Gaussian density by its reporting probability. Conditional depths of selection models
   use the unit-mass preselection law.
2. For a fresh retained cluster integrate the weighted tails and
   masses separately with [`.z_cluster()`](dot-z_cluster.md). Models with a general selection plan use [`.z_conducted()`](dot-z_conducted.md).
3. Divide the mean tail integral by `weight`, the mean total mass.
   Store `edr` for each draw. Marginal depth retains the mass for the missing count.

## What must not change

Give estimates equal initial weight. Normalize within each draw and
integrate over the full line, independently of plot limits.

## Decisions

`2026-12-31-zplot-describes-conducted-studies`

## Checks

* `tests/testthat/test-zplot.R`
* `tests/testthat/test-zplot-conditioning.R`
