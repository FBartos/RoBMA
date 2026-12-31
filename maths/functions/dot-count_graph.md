<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional observation nodes for the count models

Generate the two arm factors of [`.pair_log_rows()`](dot-pair_log_rows.md).

| | |
| --- | --- |
| Function | `.count_graph()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.compile()`](dot-compile.md), [`.pair_log_rows()`](dot-pair_log_rows.md) |
| Referred to by | [`.compile()`](dot-compile.md), [`.count_data()`](dot-count_data.md), [`.pair_log_rows()`](dot-pair_log_rows.md), [`.pair_profile()`](dot-pair_profile.md), [`PairRepetitions::logDensity()`](PairRepetitions__logDensity.md) |
| Name also occurs in | `.compile()` |

## Model and estimand of the count fitting graph

Given cluster-adjusted `linear` $`c_i`$ and within SD $`u_i`$,
let $`d_i=c_i+u_i\theta_i`$ with $`\theta_i\sim N(0,1)`$, and let
$`f_1f_2`$ be the two arm masses at $`d_i`$ and the midpoint $`M_i`$.
A likelihood weight $`w_i`$ counts the pair as $`w_i`$ repetitions, each
with its own $`(M_i,\theta_i)`$. With both integrated out the target is
$`E[f_1f_2]^{w_i}`$.

## Derivation

1. `half` is $`d_i/2`$. Binomial probabilities are
   $`\mathrm{logit}^{-1}(\mathrm{logit}(\pi_i)\pm d_i/2)`$.
   Poisson means are $`n_{ji}\exp(\phi_i\pm d_i/2)`$.
   Arm one takes the plus sign. Thus the log contrast is $`d_i`$.
2. These count nodes contribute $`f_1f_2`$ for one repetition with
   sampled $`(M_i,\theta_i)`$. For $`w_i\ne1`$ [`.compile()`](dot-compile.md) adds the
   `drmpairs` factor $`E[f_1f_2]^{w_i-1}`$, which depends on
   $`c_i`$ and $`u_i`$ only. Integrating the sampled repetition gives
   the target, and given $`(c_i,u_i)`$ it has the posterior of one repetition.

## What must not change

The weight never applies to the likelihood given `theta` and the midpoint.
The repetitions would then share both.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-count-weights.R`, `tests/testthat/test-target-kernels.R`
and `tests/testthat/test-cluster.R`
