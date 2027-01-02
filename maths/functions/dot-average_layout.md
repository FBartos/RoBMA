<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sampling coordinates of a Gaussian average

Builds the transformed outcome, predictor and innovation columns together.

| | |
| --- | --- |
| Function | `.average_layout()` in [R/gaussian-average.R](../../R/gaussian-average.R) |
| Refers to | [`.average_blocks()`](dot-average_blocks.md), [`.average_resolved()`](dot-average_resolved.md), [`.sampled_effects()`](dot-sampled_effects.md) |
| Referred to by | [`.average_blocks()`](dot-average_blocks.md) |
| Name also occurs in | `.gaussian_average()` |

## Model and estimand of the marginal sampling basis

For known sampling covariance $`V`$, the marginal covariance is
$`V+ZGZ^\top+B`$. The sampled terms have covariance $`G`$ and
$`B`$ is the independent variance already integrated by the graph.

## Derivation

1. Bind the actual designs and groups from [`.sampled_effects()`](dot-sampled_effects.md).
   Form `M` with the outcome, fitted columns and signed SE and squared SE.
2. With sampled coefficient blocks and $`B=0`$, check the fixed,
   free or nested covariance bases. For $`V=L^\top L`$, transform every
   column including `Z` by $`L^{-\top}`$. The Jacobian is constant.
3. For an intercept and $`B=bI`$, take [`.average_blocks()`](dot-average_blocks.md) with
   $`V=U\Lambda U^\top`$. Rotate by $`U^\top`$ to obtain independent
   variances $`\Lambda_{ii}+b`$. The absolute Jacobian is one.
4. For diagonal sampling errors keep the row coordinates and bind the
   diagonal multipliers and sticks where required. Check the row and
   innovation counts and call [`.average_resolved()`](dot-average_resolved.md) on the original scale.

## What must not change

Every column must undergo the same transformation. A rotation must not mix separate groups or a general diagonal residual variance.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
