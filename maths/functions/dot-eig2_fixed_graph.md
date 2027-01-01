<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Blocks without random covariance

Factor the known sampling law for fitting.

| | |
| --- | --- |
| Function | `.eig2_fixed_graph()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.eig2_graph()`](dot-eig2_graph.md), [`.multivariate_graph()`](dot-multivariate_graph.md) |
| Referred to by | [`.multivariate_graph()`](dot-multivariate_graph.md), [`MvEig2::logDensity()`](MvEig2__logDensity.md) |
| Name also occurs in | `.multivariate_graph()` |

## Model and estimand of the fixed covariance density

For $`Y\sim N(m,V)`$ compute the joint factor of [`.multivariate_graph()`](dot-multivariate_graph.md)
over connected blocks of `V`.

## Derivation

With $`V=Q\,\mathrm{diag}(\lambda)Q^\top`$ the rotated residual
$`Q^\top(y-m)`$ has independent variances $`\lambda_j`$ and unit
absolute Jacobian. Pass `eigQ` and `eigLam` with both variance additions
zero to the law of [`.eig2_graph()`](dot-eig2_graph.md). Singletons use precision $`1/V_{ii}`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
