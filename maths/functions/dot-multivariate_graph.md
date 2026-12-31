<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian likelihood with correlated sampling errors

Dispatch equivalent representations of each covariance block.

| | |
| --- | --- |
| Function | `.multivariate_graph()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.covariance_graph()`](dot-covariance_graph.md), [`.eig2_fixed_graph()`](dot-eig2_fixed_graph.md), [`.eig2_graph()`](dot-eig2_graph.md), [`.grouped_graph()`](dot-grouped_graph.md), [`.rotated_graph()`](dot-rotated_graph.md), [`.sampling_factor()`](dot-sampling_factor.md) |
| Referred to by | [`.compile()`](dot-compile.md), [`.eig2_fixed_graph()`](dot-eig2_fixed_graph.md), [`.eig2_graph()`](dot-eig2_graph.md), [`.grouped_graph()`](dot-grouped_graph.md), [`.mv_plan()`](dot-mv_plan.md) |
| Name also occurs in | `.compile()` |

## Model and estimand of the multivariate fitting law

After integrating Gaussian sources the response is $`N(m,M)`$ with
$`m`$ including the bias shift and $`M=V+ZGZ^\top`$.
Each independent block of dimension $`k`$ has log density

```math
-\tfrac12\left[k\log(2\pi)+\log|M|+(y-m)^\top M^{-1}(y-m)\right].
```

## Derivation

1. For a known shared sampling factor use `.rank_one_graph()` where
   applicable. Whitening calls [`.rotated_graph()`](dot-rotated_graph.md) with constant scales.
2. With latent sampling, [`.sampling_factor()`](dot-sampling_factor.md) gives $`V=D+LL^\top`$.
   Substitute $`m+Lz`$ and $`D`$ for $`m,V`$ with independent
   standard normal `sharedNoise` $`z`$. Marginalization restores $`M`$.
3. Use [`.eig2_fixed_graph()`](dot-eig2_fixed_graph.md) without random kernels. When the covariance
   admits it, [`.eig2_graph()`](dot-eig2_graph.md) or [`.grouped_graph()`](dot-grouped_graph.md) reduces the calculation.
   Otherwise use [`.covariance_graph()`](dot-covariance_graph.md).

## What must not change

Partition according to all sources, even when some are sampled explicitly.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
