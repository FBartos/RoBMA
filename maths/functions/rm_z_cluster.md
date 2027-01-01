<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The clustered z curve

Evaluates [`.z_cluster()`](dot-z_cluster.md) and the estimate-depth integral of `.z_conditional_selected()`.

| | |
| --- | --- |
| Function | `rm_z_cluster()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.z_cluster()`](dot-z_cluster.md), [`zcl_integrate_1d()`](zcl_integrate_1d.md), [`zcl_integrate_density()`](zcl_integrate_density.md) |
| Referred to by | none |
| Name also occurs in | `.z_cluster()`, `.z_conditional_selected()`, `.z_conducted_batch()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the clustered z curve

At one posterior draw and study let $`m=c+sU`$ for a standard normal
context, with `center` $`c`$ and `outer` $`s`$. The unselected z
score has conditional density $`f_m=N(m,\sigma^2)`$ with `inner` SD
$`\sigma`$. Write $`A(m)=\int w(z)f_m(z)\,dz`$. Return study
averages of fitted densities or extrapolated intensities on a grid,
or of extrapolated mass and two-sided tail mass.

## Derivation

1. For a new cluster, divide the location and between-cluster SD by
   the SE $`e`$ to get $`c,s`$. With within-cluster variance $`h`$,
   $`\sigma=\sqrt{1+h/e^2}`$. Extrapolation removes the regression bias shift.
2. At estimate depth, condition on the fitted cluster center $`b`$
   and observation $`y`$. Put $`d=e^2`$ for every case power and
   $`k=h/(h+d)`$. Gaussian updating gives $`c=[b+k(y-b)]/e`$,
   $`s=\sqrt{kd}/e`$. Fresh sampling error has $`\sigma=1`$.
3. Conditional selection normalizes each row before averaging. Given
   context, all other independent normalized rows integrate to one.
   [`zcl_integrate_density()`](zcl_integrate_density.md) gives $`E[f_m(z)/A(m)]`$. Multiply by
   `w_grid` for fitted ordinates and omit this multiplier for extrapolation.
4. Integrating the extrapolated intensity over the line and over
   $`|z|>t`$ gives the pair in [`zcl_integrate_1d()`](zcl_integrate_1d.md). For exempt or
   unit-weight rows use $`N(c,s^2+\sigma^2)`$ directly.
5. Multiply the study totals by `inv_K`. A failure identifies draw,
   study and cause instead of giving a usable partial mean.

## What must not change

Keep the denominator inside the context integral. The tail output is
an unnormalized mass. Preserve each grid point's requested side.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-regressions.R`
* `tests/testthat/test-maths-native-selection.R`
* `tests/testthat/test-zplot-conditioning.R`
