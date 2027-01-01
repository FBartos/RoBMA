<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Store fitted-model evidence

Keep the target and calculation settings together.

| | |
| --- | --- |
| Function | `add_marglik.brma()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.bridge_estimate()`](dot-bridge_estimate.md), [`.log_evidence()`](dot-log_evidence.md), [`.refresh_evidence()`](dot-refresh_evidence.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the attached evidence

For the fitted likelihood and prior, store $`\log\int L(y\mid t)\,dP(t)`$
including discrete model states and likelihood powers.

## Derivation

Use [`.log_evidence()`](dot-log_evidence.md) for deterministic quadrature or [`.bridge_estimate()`](dot-bridge_estimate.md)
for the normal and warp3 methods. Store controls for [`.refresh_evidence()`](dot-refresh_evidence.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-evidence.R`
