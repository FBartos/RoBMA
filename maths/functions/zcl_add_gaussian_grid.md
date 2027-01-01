<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A Gaussian grid contribution

Accumulates one quadrature node across the z grid in [`zcl_integrate_density()`](zcl_integrate_density.md).

| | |
| --- | --- |
| Function | `zcl_add_gaussian_grid()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`zcl_integrate_density()`](zcl_integrate_density.md) |
| Referred to by | [`zcl_integrate_density()`](zcl_integrate_density.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of a Gaussian grid contribution

For location $`m`$ and SD $`\sigma`$ add
$`f(x)=C\exp[-(x-m)^2/(2\sigma^2)]`$ to each retained grid ordinate.
`coeff` includes the quadrature weight, inverse selection normalizer
and $`1/(\sigma\sqrt{2\pi})`$.

## Derivation

**Step 1.** `zcl_build_grid_plan()` identifies runs with common spacing $`h`$.
Subtracting successive squared distances gives

```math
\frac{f(x+h)}{f(x)}=\exp[-(h(x-m)+h^2/2)/\sigma^2],\qquad \frac{f(x+2h)f(x)}{f(x+h)^2}=\exp(-h^2/\sigma^2).
```

**Step 2.** Start nearest the peak. Multiply `e` by `r` and `r` by `run_q`
for each outward step, reversing the sign of $`h`$ on the left.
Evaluate irregular points directly.

## What must not change

The recurrence is an identity on an evenly spaced run. Omitting points
outside `cutoff_dist` is a numerical approximation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-zplot-conditioning.R`
