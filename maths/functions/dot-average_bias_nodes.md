<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Labels and slopes of the Gaussian mixture

Identifies the prior coordinates of the two positive slopes.

| | |
| --- | --- |
| Function | `.average_bias_nodes()` in [R/gaussian-average.R](../../R/gaussian-average.R) |
| Refers to | none |
| Referred to by | [`.gaussian_average()`](dot-gaussian_average.md) |
| Name also occurs in | `.gaussian_average()` |

## Model and estimand of the slope priors

The two raw slopes have independent half-Cauchy laws with location
zero. The label selects at most one slope. Label masses need not be equal.

## Derivation

1. Check both half-lines and the nine positive prior weights.
2. Return the categorical node followed by the two raw slope nodes in
   branch order. Their scales are read from the compiled priors.

## What must not change

A truncated or shifted Cauchy has a different mixing law.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
