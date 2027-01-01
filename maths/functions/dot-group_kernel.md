<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Known covariance between grouping levels

Maps a covariance indexed by group labels to pairs of retained estimates.

| | |
| --- | --- |
| Function | `.group_kernel()` in [R/variance.R](../../R/variance.R) |
| Refers to | none |
| Referred to by | [`.marginal_scale()`](dot-marginal_scale.md), [`.mv_plan()`](dot-mv_plan.md) |
| Name also occurs in | `.joint_groups()`, `.marginal_group_scale()`, `.mv_plan()`, `.prediction_geometry()`, `.selection_for_prediction()` |

## Model and estimand of the group kernel

Given centered group effects with covariance $`G`$ at unit scale,
rows $`i,j`$ inherit $`H_{ij}=G_{g_i g_j}`$. Independent
levels have $`G=I`$. This is separate from sampling covariance.

## Derivation

**Step 1.** Align `K` by names. For `none` use $`G=K`$. For `cor` use
$`C=D^{-1}KD^{-1}`$ with $`D_{gg}=\sqrt{K_{gg}}`$.

**Step 2.** For `cor0` subtract the minimum entry of `C` from every entry
and restore the unit diagonal. For `cov0` subtract the minimum
covariance without dividing. An extended matrix of a prediction keeps the
minimum of the fitted one. With $`J`$ the matrix of ones,

```math
G_{\mathrm{cor0}}=\frac{C-\min(C)J}{1-\min(C)},\qquad G_{\mathrm{cov0}}=K-\min(K)J.
```

**Step 3.** After scaling the supplied matrix, index both axes by `group`.
This computes $`H=AGA^\top`$ for group incidence matrix `A`.

## What must not change

Repeated labels share an effect. Scaling precedes expansion to rows.

## Decisions

2027-01-01-extended-group-covariance

## Checks

`tests/testthat/test-maths-declared-priors.R`.
