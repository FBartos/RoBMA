<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior and posterior of the same projected quantity

Provides draws and single-threshold prior evaluations for inference.

| | |
| --- | --- |
| Function | `.project_target()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.scalar_prior()`](dot-scalar_prior.md), [`.scalar_projection()`](dot-scalar_projection.md) |
| Referred to by | [`.hypothesis_source()`](dot-hypothesis_source.md), [`.point_evidence()`](dot-point_evidence.md), [`.posterior_density()`](dot-posterior_density.md) |
| Name also occurs in | `.hypothesis_source()`, `.point_evidence()`, `.posterior_density()` |

## Model and estimand of an eligible contrast

Write $`T=w^\top\theta`$ without its constant offset. Let $`D`$
be the domain of the quantity and $`I`$ its inclusion event.
Use $`E=D\cap I`$ for a conditional test and $`E=D`$ otherwise.
The target laws are $`P(T\in A\mid E)`$ and
$`P(T\in A\mid E,y)`$. Each retained draw has equal posterior weight.

## Derivation

1. For linear targets pass `a$fit`, a one-row weight matrix,
   `conditional` and `target$gate` to `BayesTools::bt_project()`.
   A specified gate selects its inclusion event. Otherwise use the
   union of contributing groups after cancellation. A constant without
   a gate shifts the value without requiring inclusion. An ungated
   continuous contributor keeps all rows.
2. Intersect the event with `defined` and, if conditional, `given`.
   Apply the same restriction to the projected values and atom mask.
   For direct correlations this removes zero-variation branches.
3. `.prior_at()` passes the model, weights, threshold, conditioning
   flag and gate to `BayesTools::bt_linear_probability()` for the
   density, strict tails and mass at the threshold. Additional domain
   restrictions on nuisance states must leave that prior law intact.
4. For scalar branches [`.scalar_projection()`](dot-scalar_projection.md) and [`.scalar_prior()`](dot-scalar_prior.md)
   use the same case selection. The former keeps the sampled rows of
   eligible cases. The latter renormalizes their declared prior weights.

## What must not change

Membership is structural. A zero draw alone identifies neither exclusion
nor an atom. Undefined rows never become zero observations.

## Decisions

None recorded

## Checks

`tests/testthat/test-hypothesis-allocations.R` and `tests/testthat/test-mixture-membership.R`
