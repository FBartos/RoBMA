<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Switchable location terms of a bias average

Checks the prior factors used when summing over models.

| | |
| --- | --- |
| Function | `.average_location()` in [R/gaussian-joint.R](../../R/gaussian-joint.R) |
| Refers to | [`.gaussian_location()`](dot-gaussian_location.md) |
| Referred to by | [`.gaussian_average()`](dot-gaussian_average.md), [`.selection_gates()`](dot-selection_gates.md) |
| Name also occurs in | `.gaussian_average()`, `.selection_gates()` |

## Model and estimand of the location masks

Each location group has a fair independent switch. Included coefficients
are independent zero-centred normals and excluded effects are zero.

## Derivation

1. Obtain the actual columns from [`.gaussian_location()`](dot-gaussian_location.md).
2. Require a switch on every column. For `k` switches each pattern then
   has the same mass $`2^{-k}`$ and this factor cancels.

## What must not change

The limit applies to switches. Multiple columns of a factor can share a switch.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
