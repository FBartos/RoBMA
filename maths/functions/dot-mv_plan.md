<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random covariance with known sampling error

Assigns each random block a design, a group covariance and a source of scale.

| | |
| --- | --- |
| Function | `.mv_plan()` in [R/variance.R](../../R/variance.R) |
| Refers to | [`.check_redundant()`](dot-check_redundant.md), [`.group_kernel()`](dot-group_kernel.md), [`.kernel_plan()`](dot-kernel_plan.md), [`.multivariate_graph()`](dot-multivariate_graph.md), [`.random_design()`](dot-random_design.md) |
| Referred to by | [`.latent_cov()`](dot-latent_cov.md), [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the multivariate variance plan

Before selection, $`y=X\beta+a+u+e`$ with independent
$`e\sim N(0,V)`$ and $`u\sim N(0,T)`$. Given the branch,
[`.multivariate_graph()`](dot-multivariate_graph.md) adds the offset

```math
a_i=s(1-E_i)(\mathrm{PET}\,\mathrm{se}_i+\mathrm{PEESE}\,\mathrm{se}_i^2),
```

where $`s`$ is the effect direction, $`E_i`$ indicates exemption
and inactive slopes are zero. The covariance is unchanged. For independent
blocks with row SDs $`d_{ib}`$ and unit kernels $`H_b`$,

```math
M_{ij}=V_{ij}+T_{ij}=V_{ij}+\sum_b d_{ib}d_{jb}H_{b,ij}.
```

The plan specifies the kernels and ownership of the scales.

## Derivation

1. `.random_groups()` expands nesting into child combinations and
   parent groups for a slash, or only combinations for a colon.
   Use [`.group_kernel()`](dot-group_kernel.md) for each. No random formula means
   $`T=0`$, requiring positive definite `V`.
2. A single intercept uses its group kernel directly. For slopes
   or indices [`.random_design()`](dot-random_design.md) also applies the coefficient
   covariance. Two ordinary intercepts use weights $`1-\rho,\rho`$
   in block order. [`.kernel_plan()`](dot-kernel_plan.md) handles more general sums.
3. `.allocation_roots()` separates disjoint root SDs. An allocation
   inherits one source. A complete unallocated declaration draws
   separate SDs even when blocks inherit the same law. A shared
   scalar source reuses its coefficient, and a row source reuses
   its scale predictor.

## What must not change

A choice of `mode` changes representation only. Singularity of `V`
requires checking the sum with the declared random effects in
[`.check_redundant()`](dot-check_redundant.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-component-scale.R` and `tests/testthat/test-redundant-estimates.R`.
