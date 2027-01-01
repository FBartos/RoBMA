<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The clustered Jeffreys replay factor

Supplies the scale-dependent correction for bridge and conditional evaluations.

| | |
| --- | --- |
| Function | `rm_jeffreys()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.jeffreys_factor()`](dot-jeffreys_factor.md), [`JeffreysClustered::logDensity()`](JeffreysClustered__logDensity.md), [`jeffreys::clustered()`](jeffreys__clustered.md), [`jeffreys::log_density()`](jeffreys__log_density.md) |
| Referred to by | none |
| Name also occurs in | `.jeffreys_factor()`, `src/paired.cpp`, `src/selection_jags.cpp` |

## Model and estimand of the clustered Jeffreys replay factor

For each draw [`.jeffreys_factor()`](dot-jeffreys_factor.md) needs only $`\log h`$ in the
pre-selection prior $`h/t`$ of [`JeffreysClustered::logDensity()`](JeffreysClustered__logDensity.md),
conditional on share and row scales.

## Derivation

Set `amount` to squared row SDs including the common scale. This preserves
$`T`$ at unit argument to [`jeffreys::clustered()`](jeffreys__clustered.md). Then
[`jeffreys::log_density()`](jeffreys__log_density.md) at one gives
$`\log h=\tfrac12\log(\operatorname{tr}[(M^{-1}T)^2]/r)`$.

## What must not change

The reciprocal prior already supplies $`1/t`$. Retain the group rank at share one.

## Decisions

None recorded

## Checks

* `tests/testthat/test-jeffreys.R`
