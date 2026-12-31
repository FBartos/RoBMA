<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Diagonal plus shared-intercept likelihood after rotation

Reduce an eligible block to one scalar covariance update.

| | |
| --- | --- |
| Function | `.eig2_graph()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.multivariate_graph()`](dot-multivariate_graph.md) |
| Referred to by | [`.eig2_fixed_graph()`](dot-eig2_fixed_graph.md), [`.grouped_graph()`](dot-grouped_graph.md), [`.multivariate_graph()`](dot-multivariate_graph.md), [`MvEig2::logDensity()`](MvEig2__logDensity.md) |
| Name also occurs in | `.multivariate_graph()` |

## Model and estimand of the rotated rank-one likelihood

Use the joint Gaussian factor of [`.multivariate_graph()`](dot-multivariate_graph.md) with
$`M=V+aI+b\mathbf1\mathbf1^\top`$ for constant nonnegative variance
contributions $`a,b`$ within a block.

## Derivation

**Step 1.** Sum each scalar identity kernel coefficient times its variance into
`eigA` and each constant kernel contribution into `eigB`.
Diagonalize $`V=Q\,\mathrm{diag}(\lambda)Q^\top`$. Set
$`r=Q^\top(y-m)`$, $`u=Q^\top\mathbf1`$ (`eigU`) and
$`D=\mathrm{diag}(\lambda+a)`$. Rotation has unit absolute Jacobian.

**Step 2.** In this basis $`M`$ becomes $`D+buu^\top`$. Whiten by
$`D^{-1/2}`$. Only the direction $`D^{-1/2}u`$ has a changed
eigenvalue $`q=1+b u^\top D^{-1}u`$. Thus `drmmv_eig2` needs

```math
\log|M|=\sum_j\log D_{jj}+\log q,\qquad r^\top(D+buu^\top)^{-1}r=r^\top D^{-1}r-b(u^\top D^{-1}r)^2/q.
```

## What must not change

Use the same eigenbasis for residuals and the shared direction.
A zero shared variance gives the diagonal result directly.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
