<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Likelihood of a pair of counts as a function of the log ratio

Supplies the `drmpairs` factor of [`.count_graph()`](dot-count_graph.md) with the pair's likelihood
at a fixed log ratio, averaged over the midpoint prior.

| | |
| --- | --- |
| Function | `.pair_profile()` in [R/paired.R](../../R/paired.R) |
| Refers to | [`.count_graph()`](dot-count_graph.md), [`.pair_marginal()`](dot-pair_marginal.md), [`rm_pair_scores()`](rm_pair_scores.md) |
| Referred to by | [`PairRepetitions::logDensity()`](PairRepetitions__logDensity.md), [`rm::pair_profile_integral()`](rm__pair_profile_integral.md) |
| Name also occurs in | `.pair_log_rows()`, `.resolve()` |

## Model and estimand of the likelihood profile

For the arm masses of [`.pair_marginal()`](dot-pair_marginal.md) at log ratio $`d`$ the target is

```math
l(d)=\log E_M[f_1f_2\mid d].
```

It depends on the counts and the midpoint prior and on no sampled parameter.

## Derivation

1. [`rm_pair_scores()`](rm_pair_scores.md) at mean $`d`$ and SD zero gives $`l(d)`$ for a fixed
   midpoint, a beta prior of the probability and a normal prior of the log
   rate. `.midpoint_integral()` integrates the other priors, and the few ratios
   at which that rule does not converge, over $`x`$ of [`.pair_marginal()`](dot-pair_marginal.md).
   Start from knots around the observed log ratio that become wider with the
   distance, up to 60 from it or until $`l`$ is $`10^6`$ below its maximum.
2. A cubic spline through the knots gives values and slopes. Halve every
   interval whose midpoint it misses by more than $`10^{-5}`$, relaxed in
   proportion to the distance of $`l`$ from its maximum.
3. Beyond the last knot the native factor continues $`l`$ along its
   slope. The likelihood of a proper pair falls at least linearly there.

## What must not change

The midpoint is averaged on the likelihood scale before the log.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-count-weights.R`
