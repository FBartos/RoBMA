<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Draw by estimate matrix of paired scores

Supply normalized constants to [`Pair::integrate()`](Pair__integrate.md) for [`.pair_marginal()`](dot-pair_marginal.md).

| | |
| --- | --- |
| Function | `rm_pair_scores()` in [src/paired.cpp](../../src/paired.cpp) |
| Refers to | [`.pair_marginal()`](dot-pair_marginal.md), [`Pair::integrate()`](Pair__integrate.md) |
| Referred to by | [`.pair_marginal()`](dot-pair_marginal.md) |
| Name also occurs in | `.midpoint_average()`, `.pair_marginal()`, `src/paired.cpp` |

## Model and estimand of the native paired score matrix

At each `mean` and `sd` return the log prior expectation of the product
of both arm masses raised together to the power in `data` column five.

## Derivation

1. For two binomial arms the log count constant is
   $`w\sum_j\log{n_j\choose y_j}`$. For two Poisson arms it is
   $`-w\sum_j\log(y_j!)`$. Use $`\log(k!)=\log\Gamma(k+1)`$.
2. Add this once per pair to `prior`'s log normalizer. Pass each draw's
   location and within SD to the same pair with the supplied `rules`.

## What must not change

Rows index draws, columns index pairs. No continuity correction enters.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-sampling-graph.R`
