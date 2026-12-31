<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Recompute saved results after chain extension

Preserve the original choice of unit, controls and reporting mechanism.

| | |
| --- | --- |
| Function | `.refresh_evidence()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`log_lik.brma()`](log_lik.brma.md) |
| Referred to by | [`add_marglik.brma()`](add_marglik.brma.md), [`update.brma()`](update.brma.md) |
| Name also occurs in | `update.brma()` |

## Model and estimand of the refreshed diagnostics

For the same model and observations use the new posterior population.
For deleted unit $`D`$, raw importance ratios on retained coordinates
are $`r_s=\exp(-\ell_{sD})`$ from [`log_lik.brma()`](log_lik.brma.md). Joint evidence
retains all observations.

## Derivation

1. Bayes' formula cancels the common prior and retained factors. Normalize
   smoothed ratios for LOO. A constant column has weights $`1/S`$
   for $`S`$ draws. Call `add_loo()` or `add_waic()` with each stored
   unit and its own controls. Only LOO uses the importance ratios.
2. Call `add_marglik()` with the recorded evidence controls when needed.
   `.refresh_sensitivity()` separately re-evaluates the effect of normalizing
   after integrating retained Gaussian sources. For pre-selection contexts
   $`u`$, reporting mass $`W(u)`$ then tilts their law by $`W(u)/E W`$.

## What must not change

Reconstruct integrated effects conditional on retained outcomes before
using them with deletion weights. Extending chains does not delete data.

## Decisions

None recorded

## Checks

`tests/testthat/test-evidence.R`
