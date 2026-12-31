<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sampling covariance of the retained estimates

| | |
| --- | --- |
| Function | `.sampling_cov()` in [R/variance.R](../../R/variance.R) |
| Refers to | none |
| Referred to by | [`.latent_cov()`](dot-latent_cov.md) |
| Name also occurs in | `.fitted_sources()`, `.mv_random_shifts()`, `.ordinate_plan()`, `.prediction_context()`, `.selection_frame()`, `.selection_replication()`, `residuals.brma()` |

## Model and estimand of the sampling covariance

The sampling error has $`e\sim N(0,V)`$ before selection.

## Derivation

Return the retained `V` or, for independent errors, square the
standard errors to obtain $`V=\mathrm{diag}(\mathrm{se}_i^2)`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R`.
