<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The row-averaged z ordinates

Evaluates densities at all requested grid points within each posterior draw.

| | |
| --- | --- |
| Function | `rm_z_slices()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.z_slices()`](dot-z_slices.md) |
| Referred to by | none |
| Name also occurs in | `.z_conducted_batch()`, `.z_slices()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the row-averaged z ordinates

For each draw in [`.z_slices()`](dot-z_slices.md) average row densities or extrapolated
intensities on the z scale. Let $`m_i,s_i`$ be the supplied normal
parameters, $`a_i`$ the inverse normalizer `inv` and $`w_i(z)`$
the supplied grid weight for eligible studies, one otherwise.

## Derivation

Standardizing the grid point contributes $`1/s_i`$. Store the constant
$`a_i/(N s_i\sqrt{2\pi})`$ in `coeff` and sum

```math
N^{-1}\sum_{i=1}^N a_i w_i(z)\phi((z-m_i)/s_i)/s_i.
```

## What must not change

The input parameters are already in z units. Preserve the requested
cutoff side and keep the posterior draws separate.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-zplot.R`
