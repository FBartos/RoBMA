<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Heterogeneity switches of the Gaussian mixture

Matches the graph to a half-normal SD with one switch or two components.

| | |
| --- | --- |
| Function | `.average_scale_nodes()` in [R/gaussian-average.R](../../R/gaussian-average.R) |
| Refers to | none |
| Referred to by | [`.gaussian_average()`](dot-gaussian_average.md) |
| Name also occurs in | `.gaussian_average()` |

## Model and estimand of the SD and variance switches

Given an underlying half-normal SD $`\tau`$, a single fair switch
controls the total variance or two independent switches control
$`\tau^2 r`$ and $`\tau^2(1-r)`$ for uniform share $`r`$.

## Derivation

1. Locate the raw `tau` site and verify its half-normal law.
2. For one switch check its zero spike. For two, verify both point pairs,
   equal odds and the complementary paths in `.variance_tree()`.
3. Require the complete set of switches to match these and the location terms.

## What must not change

Keep the total live in the split representation. Never redistribute a closed component.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
