<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Likelihood of a pair of counts as a function of the log ratio

Supplies the `drmpairs` factor of [`.compile()`](dot-compile.md) with the pair's likelihood
at a fixed log ratio, averaged over the midpoint prior.

| | |
| --- | --- |
| Function | `.pair_profile()` in [R/paired.R](../../R/paired.R) |
| Refers to | [`.compile()`](dot-compile.md), [`.pair_marginal()`](dot-pair_marginal.md), [`rm_pair_scores()`](rm_pair_scores.md) |
| Referred to by | [`.pair_marginal()`](dot-pair_marginal.md), [`PairRepetitions::logDensity()`](PairRepetitions__logDensity.md), [`rm::pair_profile_integral()`](rm__pair_profile_integral.md) |
| Name also occurs in | `.effect_source()`, `.pair_log_rows()`, `.pair_marginal()`, `.resolve()` |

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
   Beyond the ends of that integral the likelihood is constant and multiplies
   the prior mass.
   Start from knots around the observed log ratio that become wider with the
   distance, up to $`10^5`$ from it or until $`l`$ is $`10^6`$ below its maximum.
2. A cubic spline through the knots gives values and slopes. Halve every
   interval whose midpoint it misses by more than $`10^{-5}`$, relaxed in
   proportion to the distance of $`l`$ from its maximum.
3. Beyond the last knot the native factor continues $`l`$ with the
   logarithm of the distance, or as a constant if $`l`$ still rises there. It
   rises to a finite limit if one arm has only events and the other none. A prior
   with polynomial tails gives $`l(d)\approx A-k\log|d|`$, and any other
   decline is faster. For weights below one the factor therefore grows more slowly
   than the likelihood of the sampled repetition falls.

## What must not change

The midpoint is averaged on the likelihood scale before the log.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-count-weights.R`
