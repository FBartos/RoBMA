<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Convergence of sampled coordinates and indicators

Builds the traces checked when a fit is assessed or updated.

| | |
| --- | --- |
| Function | `.assess_chains()` in [R/summary.R](../../R/summary.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.check_chains()`, `.fit_assessment()`, `update.brma()` |

## Model and estimand of posterior chain diagnostics

For posterior chain values $`x_{cj}`$ assess Monte Carlo error of the
mean, error relative to posterior SD, effective sample size and
between-chain agreement. A model event uses $`x_{cj}=1\{M_{cj}\in A\}`$.

## Derivation

1. Select the requested monitored coordinates excluding latent and
   random monitors. Drop a coordinate fixed to one common point in
   every declared branch. Inactive slopes are zero and unselected
   reporting weights are one. Map log-weight support by exponentiation.
2. Optionally append gate indicators and one indicator per component
   state. Pass `traces` and the retained chain labels to
   `BayesTools::bt_chain_stats()`. Pass the results, thresholds and
   `required` flag to `BayesTools::bt_check_convergence()`.

## What must not change

A constant sampled trace may still represent an uncertain parameter.
Keep the original chain boundaries and unassessable diagnostics.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
