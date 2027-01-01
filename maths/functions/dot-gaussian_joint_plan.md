<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian regression with an optional bias slope

Selects a single Gaussian regression for a joint draw.

| | |
| --- | --- |
| Function | `.gaussian_joint_plan()` in [R/gaussian-joint.R](../../R/gaussian-joint.R) |
| Refers to | [`.gaussian_location()`](dot-gaussian_location.md) |
| Referred to by | none |
| Name also occurs in | `.declare_samplers()` |

## Model and estimand of the single regression

Conditional on the row precisions, the fitted mean is a regression
plus any sampled cluster effect and an optional PET or PEESE slope.

## Derivation

1. Require the response and row precisions of the independent Gaussian graph.
2. Multiply the standard error or its square by the declared direction,
   zeroing exempt rows. Pass that column to [`.gaussian_location()`](dot-gaussian_location.md).

## What must not change

Do not interpret the precisions of a powered or correlated likelihood as independent rows.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
