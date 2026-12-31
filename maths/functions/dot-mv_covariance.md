<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Covariance on a subset of rows

Assemble either the true-effect covariance or the response covariance.

| | |
| --- | --- |
| Function | `.mv_covariance()` in [R/fit.R](../../R/fit.R) |
| Refers to | none |
| Referred to by | [`.covariance_graph()`](dot-covariance_graph.md), [`.kernel_plan()`](dot-kernel_plan.md), [`.latent_cov()`](dot-latent_cov.md), [`.mv_terms()`](dot-mv_terms.md) |
| Name also occurs in | `.conditional_effect_moments()`, `.latent_cov()` |

## Model and estimand of the marginal covariance matrix

For random contribution $`Zu`$ with $`u\sim N(0,G)`$ and independent
sampling error of covariance $`V`$, return $`ZGZ^\top`$ or
$`M=V+ZGZ^\top`$ on `rows`.

## Derivation

**Step 1.** Let $`D_j`$ be diagonal with the row SDs of the `owner` of kernel
$`K_j`$. Scaling both variables in each covariance gives

```math
ZGZ^\top=\sum_j a_j D_j K_j D_j,\qquad (D_j K_j D_j)_{il}=\tau_{ji}\tau_{jl}K_{j,il}.
```

**Step 2.** Multiply each kernel by its `weights` entry and the corresponding
`tcrossprod`. For a common `tau`, factor this outer product outside
the sum. Include `V` exactly once if `sampling` is true.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
