<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Composition of posterior updates

Combine a primary sweep with eligible additional transitions.

| | |
| --- | --- |
| Function | `.declare_samplers()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.location_transport()`](dot-location_transport.md), [`.sampler_groups()`](dot-sampler_groups.md) |
| Referred to by | none |
| Name also occurs in | `.fit_request()` |

## Model and estimand of composition of posterior updates

For posterior $`\pi`$ of `model`, each enabled update must preserve $`\pi`$
including its inactive coordinates. The estimands and indicator events are those
of the declared graph.

## Derivation

1. Resolve requested events to gate or branch sites. Select a compatible
   Gaussian plan and assign groups with [`.sampler_groups()`](dot-sampler_groups.md).
2. With no groups leave the primary sampler unchanged. Otherwise bind
   [`.location_transport()`](dot-location_transport.md) and attach the eligible study effect moves, bias model
   jumps, joint Gaussian average and joint gates outside a Gaussian joint plan.
3. If two transitions preserve the target, $`\pi K_1K_2=(\pi K_1)K_2=\pi`$.
   The extra kernel can be the identity for an unsupported graph.

## What must not change

An inactive parameter may be refreshed from its prior only when the likelihood
is invariant to it.

## Decisions

None recorded

## Checks

`tests/testthat/test-random-effect-moves.R` and
`tests/testthat/test-bias-model-jumps.R`
