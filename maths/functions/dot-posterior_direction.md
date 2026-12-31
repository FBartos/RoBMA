<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Direction for a conditional contrast

Selects a line within each prior state for [`.ordinate_plan()`](dot-ordinate_plan.md).

| | |
| --- | --- |
| Function | `.posterior_direction()` in [R/density-chart.R](../../R/density-chart.R) |
| Refers to | [`.latent_cov()`](dot-latent_cov.md), [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Referred to by | [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Name also occurs in | `.ordinate_plan()` |

## Model and estimand of the conditional direction

Let $`z`$ be the moving coefficients in one state, $`w`$ their
contrast weights and $`X=b+w^\top z`$ with fixed offset $`b`$.
Any fixed direction $`v`$ with $`w^\top v=1`$ gives the same
marginal target after averaging conditionals given $`z-vX`$.
For an unbounded Normal reference with precision $`P`$, seek the
largest conditional variance along such a line.

## Derivation

**Step 1.** Substitution of $`z+v(t-X)`$ in the quadratic form gives precision
$`v^\top Pv`$. The stationary equation $`Pv=\lambda w`$ gives

```math
v=\frac{P^{-1}w}{w^\top P^{-1}w},\qquad (v^\top Pv)^{-1}=w^\top P^{-1}w.
```

**Step 2.** At the median heterogeneity draw, `.normal_change()` solves for the
numerator. For design `X` the reference precision is

```math
P=X^\top D X+\operatorname{diag}(\mathrm{prior}).
```

Location uses diagonal entries $`h_i/(s_i^2+\tau_{wi}^2)`$ for
powers $`h_i`$, sampling SDs $`s_i`$ and within SDs $`\tau_{wi}`$.
The dense route whitens by the Cholesky factor of `V` plus
[`.latent_cov()`](dot-latent_cov.md). For log SD the independent Normal information is
$`h_i(\partial\log(s_i^2+\tau_i^2)/\partial\log\tau_i)^2/2`$
or $`2h_i(\tau_i^2/(s_i^2+\tau_i^2))^2`$.

**Step 3.** `.law_precision()` uses inverse squared prior SD or scale when
available, zero otherwise. The width-adjusted candidate takes at
least $`12/\mathrm{width}^2`$, the inverse uniform variance.
The empirical candidate uses $`R^\top Rw`$, with `residual` $`R`$
after regression on the other predictors' coefficients and a constant
(also log heterogeneity for scale). The covariance divisor cancels.

**Step 4.** With at least two moving coefficients, try the Normal direction for
a location contrast without selection or when the state has fewer
than ten rows per column of `cbind(z, others)`. With at least that
many rows, try the empirical direction if any moving bound is finite
or no Normal direction is available. If no candidate survives,
keep the original direction and mark it unverified.

**Step 5.** Normalize each `change` by its inner product with `weights`. For
bounded laws, `covered` counts feasible lines at each requested
central point (all points if none central), taking the minimum.
Include the original direction and take the first reaching a quarter
of the best count, capped at one twentieth of the state size for
single-point IWMDE. `reachable` checks the full moving box when
all counts vanish.

## What must not change

Keep the direction fixed within a state. The reference precision
only selects coordinates. Use the actual likelihood and support to
normalize. Propagate `unverified` when the search flags poor coverage.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-density.R`.
