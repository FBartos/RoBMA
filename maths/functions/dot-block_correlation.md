<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Correlation in a named covariance block

Binds a correlation selector to its fitted coordinates for [`.block_target()`](dot-block_target.md).

| | |
| --- | --- |
| Function | `.block_correlation()` in [R/hypothesis-allocation.R](../../R/hypothesis-allocation.R) |
| Refers to | [`.block_target()`](dot-block_target.md), [`.cpc_target()`](dot-cpc_target.md), [`.projected_law()`](dot-projected_law.md) |
| Referred to by | none |
| Name also occurs in | `.block_target()` |

## Model and estimand of a block correlation

For Gaussian coefficients with covariance $`\Sigma`$ on the requested
basis, a pair has correlation $`\Sigma_{ij}/\sqrt{\Sigma_{ii}\Sigma_{jj}}`$
when both variances are positive. For a centered factor, `rho` correlates
signed level contrasts and `rho_total` measures the multiple correlation
with the unit's orthogonal directions. `.projected_target()` keeps finite projections.
Other selectors require open block gates and a positive root SD or, for
explicit SDs, both selected axes positive in an unstructured block and
at least one positive axis in other structures.

## Derivation

1. With identity correlation among $`k`$ directions, the squared
   projection is $`\rho_{\rm total}^2=\sum_{j=1}^k r_j^2`$ for pair
   correlations $`r_j`$. One direction gives $`|r_1|`$. With the
   LKJ law of $`p`$ axes, [`.projected_law()`](dot-projected_law.md) gives the
   square a $`\mathrm{Beta}(k/2,\eta+(p-k-1)/2)`$ law for shape $`\eta`$.
2. Otherwise intersect the path gates with `.root_positive_event()` or
   `.axis_correlation_event()`. A common positive scale cancels. Map the
   rotated, direct or [`.cpc_target()`](dot-cpc_target.md) coordinates through `ids` and attach
   the eligible rows.

## What must not change

Keep the selected block's prior and draw columns together even when labels repeat.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
* `tests/testthat/test-coefficient-coding.R`
