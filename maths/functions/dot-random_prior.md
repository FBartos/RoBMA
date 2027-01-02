<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal prior of a random component

Resolves a random quantity for [`.prior_request()`](dot-prior_request.md) from its SD owner, fractions and correlation law.

| | |
| --- | --- |
| Function | `.random_prior()` in [R/prior-allocation.R](../../R/prior-allocation.R) |
| Refers to | [`.allocated_sd()`](dot-allocated_sd.md), [`.allocation_prior_cases()`](dot-allocation_prior_cases.md), [`.allocation_share()`](dot-allocation_share.md), [`.converted_parts()`](dot-converted_parts.md), [`.cpc_target()`](dot-cpc_target.md), [`.prior_request()`](dot-prior_request.md), [`.rotation_probability()`](dot-rotation_probability.md), [`.scale_prior()`](dot-scale_prior.md) |
| Referred to by | [`.allocated_sd()`](dot-allocated_sd.md), [`.prior_request()`](dot-prior_request.md), [`.scale_prior()`](dot-scale_prior.md) |
| Name also occurs in | `.prior_request()` |

## Model and estimand of the random block prior

For a Gaussian random block with root SD $`T`$, enclosing variance
fraction and factor product $`P`$ and local variance factors $`mW_j`$,
the coefficient variance is $`T^2PmW_j`$. A homogeneous block has
$`mW_j=1`$. The prior target is the distribution of the requested SD,
variance, fitted share, multiplier or correlation under its defining event.

## Derivation

**Step 1.** Select the root by [`.scale_prior()`](dot-scale_prior.md) at the fitted origin. For the ordinary cluster model
$`P=\rho`$ between clusters and $`P=1-\rho`$ within clusters.
Reflection maps bounds to $`[1-H,1-L]`$ with unit absolute Jacobian.
Swap beta shapes, reflect a normal mean or reverse a point or uniform interval.

**Step 2.** Recover Dirichlet concentrations from stick alphas and the final beta.
As in [`.allocation_share()`](dot-allocation_share.md), $`W_j`$ has shapes
$`\alpha_j,\sum_{k\ne j}\alpha_k`$ or is one for a single child.
The variance multiplier is $`mW_j`$ and its square root is the SD
multiplier. `.block_prior()` combines independent splits by
[`.allocation_prior_cases()`](dot-allocation_prior_cases.md) or [`.allocated_sd()`](dot-allocated_sd.md). An SD in original units that is a multiple
of one fitted SD takes this factor. Other SDs use [`.converted_parts()`](dot-converted_parts.md).

**Step 3.** For a direct correlation use its declared law. For an LKJ pair use
[`.cpc_target()`](dot-cpc_target.md)'s marginal map. Use [`.rotation_probability()`](dot-rotation_probability.md) for
shifted pairs and `.projected_prior()` for a centered factor and other converted pairs.

**Step 4.** For two separately switched intercepts without a tree let
$`W=(1-\rho,\rho)`$ and independent gates $`G_j`$ have probabilities
$`\pi_j`$. The retained total and share are

```math
T_{\rm total}=T\sqrt{G_1 W_1+G_2 W_2},\qquad S_j=\frac{G_jW_j}{G_1W_1+G_2W_2}.
```

`weights` are the products of the two Bernoulli probabilities in order
00, 10, 01, 11. For an SD a closed gate gives zero. Shares require
positive variance. A sole positive block gets one, its sibling zero.
Conditional totals require an open gate, conditional shares both.
Reweight the remaining cases to unit mass.

## What must not change

A declared tree uses its own gate rules. Keep common, allocated and
realized scales distinct. Refuse unsupported joint scale projections.

## Decisions

* `2026-10-26-rescaled-sd-keeps-its-exact-prior`
* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
* `tests/testthat/test-explicit-sd.R`
