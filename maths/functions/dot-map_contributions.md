<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coefficient products in a location projection

Distinguishes a reported coefficient from its contribution to the predictor.

| | |
| --- | --- |
| Function | `.map_contributions()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.term_matrix()`](dot-term_matrix.md) |
| Referred to by | [`.grid()`](dot-grid.md), [`.reported_terms()`](dot-reported_terms.md) |
| Name also occurs in | `.declared_operand()`, `.prior_request()`, `.reported_terms()`, `.target()` |

## Model and estimand of a projected contribution

Let $`\beta_{sj}`$ be fitted coefficient $`j`$ at joint draw $`s`$,
with declared multiplier $`m_{sj}`$ (one by default). For a location
row $`W_i`$ the target is

```math
L_{si}=\sum_j W_{ij}m_{sj}\beta_{sj}.
```

A coefficient reported in the units of its own multiplier omits that
common factor. See [`.term_matrix()`](dot-term_matrix.md) for the change of basis.

## Derivation

1. For a modified `term`, every incoming coordinate must carry the
   same multiplier to factor it out of the sum. Otherwise refuse the
   centering shift. In contribution units fold each fixed multiplier
   into `weights` and record each variable multiplier's ID in `dynamic`.
2. `.mapped_projection()` passes the weights, `conditional` and optional
   `event` to `BayesTools::bt_project()` for projected draws, membership
   and structural atoms. For variable multipliers, take `selected` rows
   under that event, multiply each coefficient by its own row's multiplier
   in `adjusted` and apply the weight matrix.
3. For such products get coordinate atom masks by projecting the identity.
   A product is fixed when both factors are fixed or one is fixed at zero.
   Mark the sum as an atom if all its nonzero terms are fixed.

## What must not change

Keep the pairing of draws. `.require_affine()` refuses an uncancelled
stochastic product for inference without a joint prior.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-priors.R`
