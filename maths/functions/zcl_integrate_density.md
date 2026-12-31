<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The reporting density integral

Computes the continuous part of the z curve before applying numerator weights.

| | |
| --- | --- |
| Function | `zcl_integrate_density()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`zcl_add_gaussian_grid()`](zcl_add_gaussian_grid.md), [`zcl_integrate_1d()`](zcl_integrate_1d.md) |
| Referred to by | [`rm_z_cluster()`](rm_z_cluster.md), [`zcl_add_gaussian_grid()`](zcl_add_gaussian_grid.md) |
| Name also occurs in | `src/mv_postfit.cpp` |

## Model and estimand of the reporting density integral

With $`m=c+sU`$, $`U\sim N(0,1)`$, let $`Z\mid m\sim N(m,\sigma^2)`$
and $`A(m)=E[w(Z)\mid m]`$. Before applying grid weights compute
$`I(z)=E[\phi((z-m)/\sigma)/(\sigma A(m))]`$ at the required points.

## Derivation

**Step 1.** A fixed mean gives one normal density divided by `norm`.
Otherwise try Gaussian quadrature in `U`, accumulating each kernel
via [`zcl_add_gaussian_grid()`](zcl_add_gaussian_grid.md). A further route halves the trapezoid
spacing in mean coordinates, using $`\phi((m-c)/s)/s`$ for
the transformed outer density.

**Step 2.** For the pointwise route, complete the square. With
$`v=s^2+\sigma^2`$, $`m_*=c+s^2(z-c)/v`$ and
$`s_*=s\sigma/\sqrt v`$, write $`\phi_a`$ for a centered
normal density with SD $`a`$. Then

```math
\phi_s(m-c)\phi_\sigma(z-m)=\phi_{\sqrt v}(z-c)\phi_{s_*}(m-m_*).
```

**Step 3.** The first factor gives `log_base` on the log scale. Pass `m_star`,
`s_eff` to [`zcl_integrate_1d()`](zcl_integrate_1d.md) for `inv_mean` under the second.
Exponentiate their summed logs.

## What must not change

The inverse normalizer still uses the original inner SD. The conditional
outer SD is smaller, so density evaluation may succeed even when total
extrapolated mass diverges.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-maths-native-selection.R`
* `maths/checks/native-gaussian.wl`
