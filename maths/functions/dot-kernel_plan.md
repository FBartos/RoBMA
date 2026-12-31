<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Covariance terms for several random blocks

Builds one expansion for the fitted graph and for evaluation on posterior draws.

| | |
| --- | --- |
| Function | `.kernel_plan()` in [R/allocation.R](../../R/allocation.R) |
| Refers to | [`.allocation_tree()`](dot-allocation_tree.md), [`.mv_covariance()`](dot-mv_covariance.md), [`.random_design()`](dot-random_design.md) |
| Referred to by | [`.allocation_tree()`](dot-allocation_tree.md), [`.evaluate_components()`](dot-evaluate_components.md), [`.mv_plan()`](dot-mv_plan.md) |
| Name also occurs in | `.mv_plan()` |

## Model and estimand of the allocated covariance expansion

Independent Gaussian blocks contribute additively. For block $`j`$
let $`D_j`$ contain its root SDs on the diagonal, $`m_j`$ be
its block multiplier, and $`\sum_k c_{jk}K_{jk}`$ its row covariance
at unit scale. The random covariance is

```math
T=\sum_{j,k}m_j c_{jk}D_j K_{jk}D_j.
```

## Derivation

1. [`.allocation_tree()`](dot-allocation_tree.md) supplies `tree$values`. An intercept
   contributes the group kernel in `blocks` with $`c_{j1}=1`$.
2. For coefficients, [`.random_design()`](dot-random_design.md) supplies `plan$kernels` and
   `plan$expressions` including the within-block split. Substitute
   block-specific parameter IDs and multiply each expression by
   its block variance multiplier once.
3. `owner` links each kernel to the block that supplies its row SDs.
   [`.mv_covariance()`](dot-mv_covariance.md) applies both diagonal factors.

## What must not change

A cross term can have a signed coefficient. Its coefficient is not a variance fraction.

## Decisions

None recorded

## Checks

`tests/testthat/test-milestone6-allocations.R`.
