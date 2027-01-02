<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reported log evidence

Retrieve the summary on the natural log scale.

| | |
| --- | --- |
| Function | `logml.brma()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.bridge_estimate()`](dot-bridge_estimate.md), [`.log_evidence()`](dot-log_evidence.md) |
| Referred to by | none |
| Name also occurs in | `.onLoad()` |

## Model and estimand of the reported log marginal likelihood

For the joint evidence $`Z`$ of [`.bridge_estimate()`](dot-bridge_estimate.md) return an estimate
of $`\log Z`$. Repeated bridges report the median of the log estimates.

## Derivation

Pass the stored bridge to `BayesTools::logml()`, otherwise use the stored
value or compute [`.log_evidence()`](dot-log_evidence.md) if the model permits it.

## Decisions

None recorded

## Checks

`tests/testthat/test-evidence.R`
