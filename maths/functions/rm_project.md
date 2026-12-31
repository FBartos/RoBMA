<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian deviation from supplied noise

Native transformation for an unselected Gaussian block, including singular covariance.

| | |
| --- | --- |
| Function | `rm_project()` in [src/selection_r.cpp](../../src/selection_r.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/paired.cpp`, `src/selection_r.cpp` |

## Model and estimand of a Gaussian innovation

For $`Z\sim N(0,I)`$ and positive semidefinite covariance $`M`$,
return the deviation with law $`N(0,M)`$ coupled to the given noise.

## Derivation

1. `Gaussian` constructs a lower triangular factor $`LL^\top=M`$.
   `transform()` returns $`LZ`$, a centered Gaussian with covariance
   $`L\,\mathrm{Cov}(Z)L^\top=M`$.

## What must not change

Preserve zero conditional variances and the ordering of coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-reconstruction.R`.
