<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated variance components

Identify free variance coordinates after marginalizing the Gaussian effects.

| | |
| --- | --- |
| Function | `.marginal_components()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.variance_tree()`](dot-variance_tree.md) |
| Referred to by | none |
| Name also occurs in | `.sampler_groups()` |

## Model and estimand of integrated variance components

For a Gaussian model with all effects integrated, the covariance is the sampling
covariance plus the sum of the active kernels times their variances. The
marginal sampler targets the root and shares conditional on all other
parameters.

## Derivation

1. Exclude explicit selection, retained charts, scale regression, component
   scales and a gated root. Obtain the split with [`.variance_tree()`](dot-variance_tree.md).
2. Map each nonzero kernel to its variance owner. Use component updates only for
   a split in which every leaf is represented.

## What must not change

A zero kernel provides no likelihood information about its owner. A gated root
keeps the update of its own gate.

## Decisions

None recorded

## Checks

`tests/testthat/test-random-effect-moves.R`
