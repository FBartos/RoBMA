<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Common graph for the bias updates

Identifies the part of the model shared by the two proposal families.

| | |
| --- | --- |
| Function | `.default_bias_set()` in [R/gaussian-joint.R](../../R/gaussian-joint.R) |
| Refers to | none |
| Referred to by | [`.gaussian_average()`](dot-gaussian_average.md) |
| Name also occurs in | `.gaussian_average()`, `.selection_gates()` |

## Model and estimand of the bias family

An averaged normal outcome has one of nine labels, with no bias,
six selection rules and two slope models in that order. Each retained
row enters once, with separate location and scale parameters.

## Derivation

1. Match the ordered labels and the observation and selection rules.
2. Exclude scale regressions, divided totals and shared or multiplied
   parameters whose dependence the location conditional does not represent.

## What must not change

Keep the existing sampler whenever the representation would omit a dependence.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
