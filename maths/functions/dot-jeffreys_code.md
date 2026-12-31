<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Jeffreys SD in the fitted graph

Builds the distribution call and its covariance inputs for JAGS.

| | |
| --- | --- |
| Function | `.jeffreys_code()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | [`.compile()`](dot-compile.md), [`.jeffreys_rank()`](dot-jeffreys_rank.md), [`jeffreys::clustered()`](jeffreys__clustered.md), [`jeffreys::dense()`](jeffreys__dense.md), [`jeffreys::log_density()`](jeffreys__log_density.md) |
| Referred to by | [`.compile()`](dot-compile.md), [`JeffreysClustered::logDensity()`](JeffreysClustered__logDensity.md), [`JeffreysCov::logDensity()`](JeffreysCov__logDensity.md) |
| Name also occurs in | `.compile()` |

## Model and estimand of the graph prior

For $`y\sim N(X\beta,V+t^2 S)`$ use the conditional density
$`h/t`$ of [`jeffreys::log_density()`](jeffreys__log_density.md). Hold all parameters of `S`
fixed in the information calculation and update `S` with the draw.

## Derivation

**Step 1.** Let $`d_i`$ be `relative` from `BayesTools::bt_regression()`
or one. Pass $`v_i`$, $`d_i^2`$, share and group codes to
`drmjeffreys()` for [`jeffreys::clustered()`](jeffreys__clustered.md).

**Step 2.** With known `V` stack its blocks and corresponding kernel blocks
in column order. Pass sizes, reordered $`d_i`$, kernel weights
from `expr` and the state rank from [`.jeffreys_rank()`](dot-jeffreys_rank.md) to
`drmjeffreyscov()`. Each block uses [`jeffreys::dense()`](jeffreys__dense.md) with

```math
S_{ij}=d_i d_j\sum_k w_k K_{k,ij}.
```

**Step 3.** [`.compile()`](dot-compile.md) passes the distribution as `improper` to
`BayesTools::bt_regression()` in place of the reciprocal law.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`.
