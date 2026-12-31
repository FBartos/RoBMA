<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Heterogeneity of one new true effect

Combines the random blocks for one marginal row, draw by draw.

| | |
| --- | --- |
| Function | `.marginal_scale()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.group_kernel()`](dot-group_kernel.md), [`.marginal_design_sd()`](dot-marginal_design_sd.md), [`.marginal_plan_q()`](dot-marginal_plan_q.md) |
| Referred to by | [`.marginal_design_matrix()`](dot-marginal_design_matrix.md), [`.marginal_plan_q()`](dot-marginal_plan_q.md), [`summary.marginal_means.brma()`](summary.marginal_means.brma.md) |
| Name also occurs in | `summary.marginal_means.brma()` |

## Model and estimand of the marginal predictive SD

Given a posterior draw and a grid row, a new true effect has mean
$`\mu`$ and independent centered Gaussian block contributions
$`q_j^\top b_j`$, with
$`\operatorname{Cov}(b_j)=r_j t_j^2 G_j`$.
Here $`r_j`$ is the group kernel diagonal, $`t_j`$ the block
scale and $`G_j`$ the remaining covariance shape. Its SD is

```math
\tau_*=\sqrt{\sum_j r_j t_j^2 q_j^\top G_j q_j}.
```

Without explicit blocks use the common SD at the grid setting.

## Derivation

**Step 1.** [`.marginal_design_sd()`](dot-marginal_design_sd.md) averages each scale regression. A common
root supplies `common_sd` and `.mv_weights()` carries the allocation.
For component roots, use the root SD or, for separate axis SDs,
$`b=(\sum_{i=1}^k b_i^2/k)^{1/2}`$. Multiply the resulting
`root_sds` by the square root of the block's `.mv_shares()` entry.
Keep the corresponding shape weights from `.mv_weights()`.

**Step 2.** `.marginal_group_scale()` uses one without an active known group.
For an active fitted group it takes the diagonal of [`.group_kernel()`](dot-group_kernel.md).
An unseen group has unit diagonal under correlation scaling.
An unknown diagonal or missing random design leaves the interval
unavailable.

**Step 3.** For each `owner` multiply `shape` by `r_diag` times `block_sd`
squared. An intercept has unit loading. For a structured block
use [`.marginal_plan_q()`](dot-marginal_plan_q.md) and expand the quadratic form over
`plan$pairs`, which stores each symmetric pair once.

```math
q^\top Gq=\sum_i q_i^2G_{ii}+2\sum_{i<k}q_iq_kG_{ik}.
```

**Step 4.** Sum columns for each draw. Check negative totals against
$`10^{-12}\max(1,\sum |\mathrm{shape}|)`$ before taking the
square root with negative roundoff set to zero.

## What must not change

Use the covariance of the averaged random design. Omit sampling
variance and retain the draw order for the location's event mask.

## Decisions

None recorded

## Checks

* `maths/checks/marginal-variance.wl`
* `tests/testthat/test-maths-marginal-means.R`
* `tests/testthat/test-marginal-pi.R`
