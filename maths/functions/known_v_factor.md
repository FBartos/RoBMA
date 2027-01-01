<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sampling error from independent and shared sources

Declare the sampling covariance before row selection.

| | |
| --- | --- |
| Function | `known_v_factor()` in [R/outcomes.R](../../R/outcomes.R) |
| Refers to | none |
| Referred to by | [`.sampling_factor()`](dot-sampling_factor.md) |
| Name also occurs in | `.gaussian_inputs()`, `.prediction_covariance()` |

## Model and estimand of the sampling factor representation

For independent standard normal vectors $`e,z`$, sampling error is
$`\epsilon=D^{1/2}e+Lz`$, with $`D=\mathrm{diag}(\text{diagonal})`$
and $`L`$ the `loading` matrix. The target is its covariance.

## Derivation

The cross terms have mean zero. Store the two parts of $`V=D+LL^\top`$
so that row selection can act on both covariance axes.

## What must not change

The selection rule applies to the whole sampling error.

## Decisions

None recorded

## Checks

`tests/testthat/test-model-resolution.R`
