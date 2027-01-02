<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional updates of the fitted graph

Assign disjoint sets of sites to the enabled joint and scalar updates.

| | |
| --- | --- |
| Function | `.sampler_groups()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | none |
| Referred to by | [`.declare_samplers()`](dot-declare_samplers.md), [`.dense_selection_exchange()`](dot-dense_selection_exchange.md) |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of conditional updates of the fitted graph

The target of each group is the graph conditional on all other sites. Gaussian
collapse integrates active normal coefficients and declared standard normal
innovations. Corrected selection updates retain the normalized reporting
likelihood.

## Derivation

1. Reserve indicator readouts before assigning other groups. Use the Gaussian
   plan only for its declared columns and compatible scales.
2. Allocate locations, bias parameters and eligible innovations using `working`.
   An inverse change from loading $`a`$ to $`a'`$ maps $`z`$ to
   $`az/a'`$ and has absolute determinant $`|a/a'|^d`$ in dimension $`d`$.
   Disable that scale shortcut for dependent SD laws.
3. Group correlated retained innovations for elliptical updates. A rotation of
   two independent standard normals preserves their joint prior. The slice uses
   the remaining likelihood.
4. Assign remaining finite, gated and continuous sites. Use coarse proposals
   only for coupled selection blocks with the full correction.

## What must not change

Each claimed site enters one primary group. A proposed change must retain every
changing prior and observation factor.

## Decisions

None recorded

## Checks

`tests/testthat/test-random-effect-moves.R` and
`tests/testthat/test-sampler-ownership.R`
