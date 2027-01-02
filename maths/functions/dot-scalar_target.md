<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar test branches and their inclusion events

Pairs each eligible prior state with the posterior rows that realize it.

| | |
| --- | --- |
| Function | `.scalar_target()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.allocation_cases()`](dot-allocation_cases.md), [`.block_target()`](dot-block_target.md), [`.cpc_target()`](dot-cpc_target.md), [`.divided_part()`](dot-divided_part.md), [`.scalar_prior()`](dot-scalar_prior.md), [`.scalar_projection()`](dot-scalar_projection.md), [`.scale_target()`](dot-scale_target.md), [`.total_division()`](dot-total_division.md) |
| Referred to by | [`.allocation_prior_cases()`](dot-allocation_prior_cases.md), [`.block_target()`](dot-block_target.md), [`.declared_operand()`](dot-declared_operand.md), [`.division_target()`](dot-division_target.md), [`.scalar_projection()`](dot-scalar_projection.md), [`.share_target()`](dot-share_target.md), [`.transformed_correlation()`](dot-transformed_correlation.md) |
| Name also occurs in | `.allocation_prior_cases()`, `.block_target()`, `.declared_operand()`, `.density_values()`, `.posterior_density()`, `hypothesis_quantities.brma()` |

## Model and estimand of a scalar branch

For model state $`j`$, let $`X_j`$ denote the named raw SD,
fraction, correlation, multiplier or bias slope. The test concerns
$`wX_j^p`$ or $`w\log X_j`$ in the population where it is
defined. Conditional tests also require inclusion of the final contrast,
except that a single model with spike-and-slab priors averages over
the spike under either setting (`.averages_spikes()`). For two
separately switched components let $`T`$ be the
root SD, $`U_1=1-\rho`$, $`U_2=\rho`$ and $`G_k`$ their gates.
Component variance, realized total variance and realized fraction are

```math
V_k=G_k T^2 U_k,\qquad V=\sum_k V_k,\qquad P_k=V_k/V\quad(V>0).
```

## Derivation

1. [`.allocation_cases()`](dot-allocation_cases.md), [`.block_target()`](dot-block_target.md) and `.axis_target()`
   supply structured branches. [`.scale_target()`](dot-scale_target.md) and
   `.scale_total_target()` give SDs at the fitted origin. Only the scale
   intercept moves to the original origin.
   Use `.projected_target()`, `.rotated_correlation()` or [`.cpc_target()`](dot-cpc_target.md)
   for their respective covariance maps. Direct correlations retain
   only defined rows.
2. With two separate gates of prior probabilities $`\pi_k`$,
   a pattern has probability $`\prod_k\pi_k^{G_k}(1-\pi_k)^{1-G_k}`$.
   Intersect the sampled event masks in `rows`. A component SD
   conditions on its gate and the total on at least one open gate.
   For a fraction retain positive roots and at least one open gate,
   multiplying prior mass by `p_tau_pos`. A single survivor gives a
   structural zero or one. Conditional fractions require both gates.
3. For an ungated coefficient with variance multiplier $`d`$,
   share $`U`$ and unmixed change of basis $`b`$, the SD is
   $`|b|T\sqrt{dU}`$. `multiplier` absorbs the constant factor.
   `.multiplier_cases()` omits the root SD itself. Keep multipliers
   defined when the root is absent. A mixed axis needs its fitted basis.
4. `add` multiplies the gate probability by the root and allocation
   mixture probabilities and intersects `state` with the corresponding
   membership masks from `.mixture_choice()`. A separate allocation
   null remains a nuisance law for a component SD. Direct conditional
   allocation tests require its alternative. A PET or PEESE slope
   has the selected bias law on its own branch and a zero atom elsewhere.
5. `.scalar_case()` folds deterministic factors into `slope` and
   `shift`. [`.scalar_prior()`](dot-scalar_prior.md) normalizes the state probabilities and
   [`.scalar_projection()`](dot-scalar_projection.md) uses the matching draws.
6. With [`.total_division()`](dot-total_division.md) the root SD is the remaining heterogeneity. `divided`
   lets [`.divided_part()`](dot-divided_part.md) give the prior of its parts.

## What must not change

A closed gate can produce an atom or an undefined quantity depending
on the denominator. Preserve the distinction and the same eligibility
rule in the prior and posterior.

## Decisions

None recorded

## Checks

`tests/testthat/test-hypothesis-allocations.R` and `tests/testthat/test-density.R`.
