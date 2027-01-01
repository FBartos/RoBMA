<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The precomputed selected quantiles

Uses externally supplied bin integrals and search limits.

| | |
| --- | --- |
| Function | `rm_selected_mixture_quantiles()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`solve_selected_quantiles()`](solve_selected_quantiles.md) |
| Referred to by | none |
| Name also occurs in | `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the precomputed selected quantiles

For a normalized mixture of interval-weighted normals and atoms,
return the generalized inverse at each requested probability.

## Derivation

Pass `adjusted` as the coefficients of the Gaussian densities within
bins and `prefix` as their cumulative mass at each lower edge to
[`solve_selected_quantiles()`](solve_selected_quantiles.md). The mean and SD of equally weighted
unselected normals supply only a starting guess.

## What must not change

The caller supplies a valid bracket and separate atom masses.
This entry point disables the chart bracket checks.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
