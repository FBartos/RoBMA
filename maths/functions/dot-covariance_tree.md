<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Shared branch representation of a group covariance

Recover a tree only when it reproduces the supplied covariance.

| | |
| --- | --- |
| Function | `.covariance_tree()` in [R/fit.R](../../R/fit.R) |
| Refers to | none |
| Referred to by | [`.grouped_graph()`](dot-grouped_graph.md) |
| Name also occurs in | `.grouped_graph()` |

## Model and estimand of the tree kernel

For independent Gaussian increments of branch variances $`l_e`$ and
tip path indicators $`P_{ie}`$, the covariance must satisfy
$`R_{ij}=\sum_e P_{ie}l_eP_{je}`$.

## Derivation

1. A common ancestor has depth equal to shared path length. Single linkage
   on `size` minus $`R`$ proposes merges in decreasing depth order.
   Set tip depths to the diagonal and internal depths to `size` minus height.
2. Subtract parent depth (zero above the root) to obtain `length`.
   For $`s=\max_i R_{ii}`$ (`size`), collapse internal edges of length
   at most $`10^{-10}s`$ and require tip lengths above $`10^{-8}s`$.
3. Rebuild the paths via `parent`. Accept only if every entry of
   $`P\,\mathrm{diag}(l)P^\top`$ agrees with $`R`$ within $`10^{-9}s`$.

## What must not change

An unavailable tree leaves the group covariance in the dense calculation.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
