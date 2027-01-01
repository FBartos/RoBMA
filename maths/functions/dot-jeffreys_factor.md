<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Jeffreys correction in posterior calculations

Supplies the factor needed by the bridge and by conditional density calculations.

| | |
| --- | --- |
| Function | `.jeffreys_factor()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | [`.study_scales()`](dot-study_scales.md), [`jeffreys::log_density()`](jeffreys__log_density.md) |
| Referred to by | [`.bridge_likelihood()`](dot-bridge_likelihood.md), [`.check_improper()`](dot-check_improper.md), [`jeffreys::log_density()`](jeffreys__log_density.md), [`rm_jeffreys()`](rm_jeffreys.md), [`rm_jeffreys_cov()`](rm_jeffreys_cov.md) |
| Name also occurs in | `.bridge_likelihood()`, `.jeffreys_change()` |

## Model and estimand of the prior correction

For the pre-selection normal model with covariance $`M=V+T`$,
the stored reciprocal law accounts for $`1/t`$ at the intercept
SD $`t`$. The remaining log prior per draw is

```math
\log h=\tfrac12\log\{\mathrm{tr}[(M^{-1}T)^2]/\mathrm{rank}(T)\}.
```

## Derivation

1. `tau` already contains $`t d_i`$ from [`.study_scales()`](dot-study_scales.md).
   Pass squared sampling errors, group and share or the known
   covariance, kernels, `.mv_weights()`, partition and state rank.
   The native routines evaluate [`jeffreys::log_density()`](jeffreys__log_density.md) at one,
   since the SD is already included in `T`.
2. For a conditional proposal `.jeffreys_change()` subtracts the
   retained $`\log h`$ from the proposed one, matching repeated
   `rows` back to each original draw.

## What must not change

Recompute the correction when a share, slope or correlation changes
even at fixed intercept SD. Count the reciprocal density only once.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-jeffreys.R`.
