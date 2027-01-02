<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar hypotheses within a named random block

Combines the block SD and coefficient allocation for [`.scalar_target()`](dot-scalar_target.md).

| | |
| --- | --- |
| Function | `.block_target()` in [R/scalar-blocks.R](../../R/scalar-blocks.R) |
| Refers to | [`.allocation_cases()`](dot-allocation_cases.md), [`.allocation_share()`](dot-allocation_share.md), [`.scalar_target()`](dot-scalar_target.md), [`.scale_target()`](dot-scale_target.md) |
| Referred to by | [`.block_correlation()`](dot-block_correlation.md), [`.scalar_target()`](dot-scalar_target.md) |
| Name also occurs in | `.scalar_quantity()` |

## Model and estimand of a coefficient SD, variance, share or multiplier

For centered Gaussian coefficients in block $`b`$, let $`T_b`$
be its fitted SD scale and $`U_j`$ the local Dirichlet fraction.
With variance multiplier $`m`$, the fitted covariance has diagonal

```math
V_j=T_b^2 m U_j.
```

For a mean-variance allocation $`m=p`$ so the mean of the $`p`$
variances is $`T_b^2`$. A total-variance split uses $`m=1`$.
The SD is $`\sqrt{V_j}`$. The fitted share $`U_j`$ requires positive
block variance. Multipliers $`\sqrt{mU_j},mU_j`$ exist even on excluded rows.

## Derivation

1. Use the block's own scale from [`.scale_target()`](dot-scale_target.md) or the cases for
   $`T_b`$ from [`.allocation_cases()`](dot-allocation_cases.md). An aggregate stops here.
   Independent axes and correlations have separate targets.
2. Recover the local shapes from the stick alphas and final beta.
   [`.allocation_share()`](dot-allocation_share.md) supplies the marginal. Multiply both affine
   coefficients by $`\sqrt m`$ and append the share once. Without a local
   allocation the factor is one. An unmixed original SD also takes the
   absolute diagonal entry of `basis`.
3. For the share retain the union of rows with nonzero block scale.
   For a multiplier sum `probability` over included cases and take the union
   of their rows as `event`. Give the same multiplier law to the complementary
   event with the remaining mass. Conditional tests keep the included branch.
   Set `power` to two for variance and variance multipliers.

## What must not change

Use the declared scale owner and multiplier. Keep fitted shares on their fitted basis.
Do not require positive heterogeneity for a multiplier.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
