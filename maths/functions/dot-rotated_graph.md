<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian likelihood in transformed coordinates

Apply the same linear map to observations, means and covariance sources.

| | |
| --- | --- |
| Function | `.rotated_graph()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.covariance_graph()`](dot-covariance_graph.md), [`.mv_terms()`](dot-mv_terms.md) |
| Referred to by | [`.multivariate_graph()`](dot-multivariate_graph.md), [`.sampling_eigen()`](dot-sampling_eigen.md) |
| Name also occurs in | `.multivariate_graph()` |

## Model and estimand of the transformed Gaussian density

For a fixed invertible `rotate` matrix $`T`$ and $`Y\sim N(m,M)`$,
the graph evaluates $`TY\sim N(Tm,TMT^\top)`$.
The original log density equals the transformed one plus $`\log|\det T|`$.

## Derivation

1. For $`V=Q\Lambda Q^\top`$ and a scalar identity addition
   $`c\tau^2 I`$, set $`T=Q^\top`$. The `whiteVar` entries are
   $`\lambda_i+c\tau^2`$ and the absolute determinant is one.
2. For one kernel and positive definite $`V=LL^\top`$, diagonalize
   $`L^{-1}KL^{-\top}=P\Delta P^\top`$. Then $`T=P^\top L^{-1}`$
   gives $`T(V+aK)T^\top=I+a\Delta`$ with `genScale` $`a=\tau^2 c`$
   for kernel coefficient $`c`$.
   The log correction is $`-\sum_i\log L_{ii}`$ per block.
3. Otherwise rotate each block by the sampling eigenvectors, transform
   every kernel to $`Q^\top K_j Q`$ and use [`.covariance_graph()`](dot-covariance_graph.md).

## What must not change

Only data constants may drop out of posterior sampling. [`.mv_terms()`](dot-mv_terms.md)
evaluates the original density for evidence and deletion.

## Decisions

None recorded

## Checks

`maths/checks/sampling-graph-whitening.wl` and `tests/testthat/test-maths-sampling-graph-gates.R`
