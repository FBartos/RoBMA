<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian blocks with crossed group memberships

Compress the covariance by group for diagonal sampling errors.

| | |
| --- | --- |
| Function | `.grouped_graph()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.covariance_tree()`](dot-covariance_tree.md), [`.eig2_graph()`](dot-eig2_graph.md), [`.multivariate_graph()`](dot-multivariate_graph.md) |
| Referred to by | [`.multivariate_graph()`](dot-multivariate_graph.md), [`MvGrouped::logDensity()`](MvGrouped__logDensity.md), [`MvTree::logDensity()`](MvTree__logDensity.md) |
| Name also occurs in | `.multivariate_graph()` |

## Model and estimand of the grouped Gaussian factor

With membership matrices $`Z,S`$ and group covariance $`R`$,
the target is the [`.multivariate_graph()`](dot-multivariate_graph.md) block density with

```math
M=\mathrm{diag}(v+w_0)+w_1ZZ^\top+S(w_2 I+w_3R)S^\top.
```

## Derivation

**Step 1.** Identify scalar identity kernels, repeated memberships and a possible
group matrix by expanding `R_small` with `canon`. Sum squared SDs
times kernel coefficients and scalar factors into `grpW0` through
`grpW3`. Missing terms have weight zero.

**Step 2.** Set $`A=\mathrm{diag}(v+w_0)+w_1ZZ^\top`$. Within each membership
the rank-one update of [`.eig2_graph()`](dot-eig2_graph.md) gives the determinant and solve.
Factor $`w_2I+w_3R=FF^\top`$ using the eigensystem of $`R`$
and put $`U=SF`$. With $`C=I+U^\top A^{-1}U`$, elimination gives

```math
|M|=|A||C|,\qquad M^{-1}=A^{-1}-A^{-1}UC^{-1}U^\top A^{-1}.
```

**Step 3.** Pass memberships and the eigensystem to `drmmv_grouped` or the
equivalent branch representation of [`.covariance_tree()`](dot-covariance_tree.md) to `drmmv_tree`.
For a singleton the variance is $`v_i+w_0+w_1+w_2+w_3R_{gg}`$.

## What must not change

Repeated levels share the same random variable. Preserve both grouping
partitions when they cross.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
