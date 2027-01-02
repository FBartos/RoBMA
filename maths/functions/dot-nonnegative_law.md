<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Restriction of an SD prior

| | |
| --- | --- |
| Function | `.nonnegative_law()` in [R/request.R](../../R/request.R) |
| Refers to | none |
| Referred to by | [`.scalar_mixture()`](dot-scalar_mixture.md) |
| Name also occurs in | `.resolve()`, `.scalar_mixture()`, `.scale_intercept()` |

## Model and estimand of nonnegative heterogeneity

Each proper continuous component with density $`f`$ restricted to
nonnegative SDs has density $`1_{\{t\ge0\}} f(t)/P_f(t\ge0)`$.

## Derivation

Set each eligible unbounded lower limit to zero for normalization
by BayesTools, retaining the original mixture probabilities and
any admissible atoms.

## Decisions

None recorded

## Checks

`tests/testthat/test-restored-behaviour.R`.
