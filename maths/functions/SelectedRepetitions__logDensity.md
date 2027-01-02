<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Additional repetitions of a selected estimate

[`.selection_graph()`](dot-selection_graph.md) adds this `drmselrepeat` factor for each weighted estimate if publication conditions on its estimate-level effect.

| | |
| --- | --- |
| Function | `SelectedRepetitions::logDensity()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.selection_graph()`](dot-selection_graph.md), [`rm::selected_repetition()`](rm__selected_repetition.md) |
| Referred to by | none |
| Name also occurs in | `src/mv_postfit.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the additional selected repetitions

A weight $`w`$ counts the estimate as $`w`$ repetitions with their own estimate-level effects. Let $`L`$ be the density
of one of them with this effect integrated out, as in [`selected_repetition()`](rm__selected_repetition.md). At the signed mean `p[0]`, which includes the
other retained effects and the bias shift, effect SD `p[1]`, sampling precision `p[2]` and SE `p[3]` return

```math
(w-1)\log L.
```

## Derivation

The graph samples the effect of one repetition, whose `drmunisel` factor integrates to $`L`$ over that effect. With this factor the
estimate contributes $`L^w`$ to the posterior of the shared parameters, and the sampled effect has the posterior of one repetition.
`p[6]` is the bin of the outcome or zero for an exempt estimate, `p[7]` is $`w-1`$.

## What must not change

The exponent applies after the integral. It is negative for weights below one, where the total exponent $`w`$ is still positive.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-selection-weights.R`
