<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Cholesky likelihood for general Gaussian blocks

Generate each marginal density in the fitted row order.

| | |
| --- | --- |
| Function | `.covariance_graph()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.mv_covariance()`](dot-mv_covariance.md) |
| Referred to by | [`.multivariate_graph()`](dot-multivariate_graph.md), [`.rotated_graph()`](dot-rotated_graph.md), [`BlockCovChol::evaluate()`](BlockCovChol__evaluate.md) |
| Name also occurs in | `.multivariate_graph()`, `.rotated_graph()` |

## Model and estimand of the block Cholesky factor

For the covariance $`M`$ in [`.mv_covariance()`](dot-mv_covariance.md), the block likelihood
is the density of $`m+Lz`$ where $`LL^\top=M`$ and $`z\sim N(0,I_k)`$.

## Derivation

**Step 1.** Sum kernels sharing both coefficient expression and scale node.
Restrict to the active sums on `rows`. Supply known covariance, weights,
kernel entries and aligned SDs to `rmblockchol` or factor fixed `V`.

**Step 2.** `cholBlock` stores the lower triangle by rows. Solving $`Lz=y-m`$
and applying the Jacobian gives the `drmmvchol` log factor

```math
-k\log(2\pi)/2-z^\top z/2-\sum_i\log L_{ii}.
```

**Step 3.** For one row use precision $`1/L_{11}^2`$. For noncontiguous rows
gather the center in exactly the order used for the covariance.

## What must not change

Equal coefficient expressions with different scale owners cannot be merged.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
