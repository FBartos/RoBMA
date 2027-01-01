<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Extension of a fitted analysis

Keep the posterior target fixed when requesting more samples.

| | |
| --- | --- |
| Function | `update.brma()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.fit_request()`](dot-fit_request.md), [`.new_analysis()`](dot-new_analysis.md), [`.refresh_evidence()`](dot-refresh_evidence.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the extended population

The target is the same $`p(j,t\mid y)`$ as in [`.fit_request()`](dot-fit_request.md).
All retained outcomes, designs, priors, publication events, latent structure
and likelihood powers remain in the model.

## Derivation

1. For automatic extension pass the fit and diagnostic growth to
   `BayesTools::bt_extension_draws()`. Pass the original fit, extension
   size, adaptation and execution controls to `BayesTools::bt_refit()`.
2. Bind the new population with [`.new_analysis()`](dot-new_analysis.md). Recompute saved
   diagnostics and evidence through [`.refresh_evidence()`](dot-refresh_evidence.md) when requested,
   otherwise drop them. Without extension `.same_population()` retains
   the existing draws and results.

## What must not change

A change of labels or execution settings does not change conditioning.
The method cannot fit a new formula or delete observations.

## Decisions

None recorded

## Checks

`tests/testthat/test-evidence.R`
