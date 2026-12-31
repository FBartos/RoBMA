<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional observation nodes for the count models

Generate the two arm factors of [`.pair_log_rows()`](dot-pair_log_rows.md).

| | |
| --- | --- |
| Function | `.count_graph()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.pair_log_rows()`](dot-pair_log_rows.md) |
| Referred to by | [`.compile()`](dot-compile.md), [`.count_data()`](dot-count_data.md) |
| Name also occurs in | `.compile()` |

## Model and estimand of the count fitting graph

Given cluster-adjusted `linear` $`c_i`$ and within SD $`u_i`$,
let $`d_i=c_i+u_i\theta_i`$ with $`\theta_i\sim N(0,1)`$.
The conditional target is $`(f_1 f_2)^{w_i}`$ with one shared midpoint.

## Derivation

1. `half` is $`d_i/2`$. Binomial probabilities are
   $`\mathrm{logit}^{-1}(\mathrm{logit}(\pi_i)\pm d_i/2)`$.
   Poisson means are $`n_{ji}\exp(\phi_i\pm d_i/2)`$.
   Arm one takes the plus sign. Thus the log contrast is $`d_i`$.
2. Use the actual count nodes without weights. Otherwise the probability
   of a Poisson zero at mean $`-w_i(\log f_1+\log f_2)`$ is exactly
   the required factor, including the factorials.

## What must not change

The power applies to neither `theta` nor the midpoint prior.

## Decisions

None recorded

## Checks

`tests/testthat/test-target-kernels.R` and `tests/testthat/test-cluster.R`
