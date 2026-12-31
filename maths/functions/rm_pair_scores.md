<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Draw by estimate matrix of paired scores

Supply normalized constants to [`Pair::integrate()`](Pair__integrate.md) for [`.pair_marginal()`](dot-pair_marginal.md).

| | |
| --- | --- |
| Function | `rm_pair_scores()` in [src/paired.cpp](../../src/paired.cpp) |
| Refers to | [`.pair_marginal()`](dot-pair_marginal.md), [`Pair::integrate()`](Pair__integrate.md) |
| Referred to by | [`.pair_marginal()`](dot-pair_marginal.md), [`.pair_profile()`](dot-pair_profile.md) |
| Name also occurs in | `.midpoint_average()`, `.pair_marginal()`, `.pair_profile()`, `src/paired.cpp` |

## Model and estimand of the native paired score matrix

At each `mean` and `sd` return the log prior expectation of the product
of both arm masses for one entry of the pair.

## Derivation

1. For two binomial arms the log count constant is
   $`\sum_j\log{n_j\choose y_j}`$. For two Poisson arms it is
   $`-\sum_j\log(y_j!)`$. Use $`\log(k!)=\log\Gamma(k+1)`$.
2. Add this once per pair to `prior`'s log normalizer. Pass each draw's
   location and within SD to the same pair with the supplied `rules`.

## What must not change

Rows index draws, columns index pairs. No continuity correction enters.
[`.pair_marginal()`](dot-pair_marginal.md) multiplies the score by the likelihood weight.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-sampling-graph.R`
