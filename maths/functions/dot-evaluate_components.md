<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Block and kernel weights at each draw

| | |
| --- | --- |
| Function | `.evaluate_components()` in [R/allocation.R](../../R/allocation.R) |
| Refers to | [`.allocation_tree()`](dot-allocation_tree.md), [`.component_scales()`](dot-component_scales.md), [`.kernel_plan()`](dot-kernel_plan.md) |
| Referred to by | none |
| Name also occurs in | `.mv_shares()`, `.mv_weights()` |

## Model and estimand of the evaluated allocation

For one draw, return the block variance multiplier $`m_j`$ or,
when `expanded`, the coefficient of each kernel given the row SDs.
Write $`c_{jk}`$ for the within-block coefficient of kernel $`k`$.

## Derivation

1. Evaluate `shares` by block or `expressions` by kernel. With a
   common SD, [`.kernel_plan()`](dot-kernel_plan.md) gives $`m_j c_{jk}`$. With component
   scales, `.component_scale_kernels()` gives R just $`c_{jk}`$
   because [`.component_scales()`](dot-component_scales.md) multiplies both SDs by $`\sqrt{m_j}`$.
   The graph uses root SDs and $`m_j c_{jk}`$.
2. Multiply by the owner's formula switch only when allocation gates
   are absent, since [`.allocation_tree()`](dot-allocation_tree.md) embeds those gates already.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-maths-declared-priors-allocation.R`.
