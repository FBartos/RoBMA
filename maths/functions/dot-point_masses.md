<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Grouped spike masses for display

| | |
| --- | --- |
| Function | `.point_masses()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | none |
| Referred to by | [`.posterior_density()`](dot-posterior_density.md), [`.prior_density_parts()`](dot-prior_density_parts.md) |
| Name also occurs in | `.density_panel()`, `.posterior_density()`, `.prior_density_parts()` |

## Model and estimand of displayed atoms

Display each group $`G`$ of nearby atoms as one spike of mass
$`\sum_{j\in G}m_j`$ at its smallest location. Distinct points can
share a spike.

## Derivation

Group adjacent sorted locations separated by at most
$`10^{-12}\max_j |x_j|`$, then sum `mass` at each group's first location.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-marginal-means.R`
