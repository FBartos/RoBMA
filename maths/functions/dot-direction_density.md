<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Projected variance fraction of two coefficients

Provides the continuous law and quadrature for [`.shifted_axis()`](dot-shifted_axis.md) and `.independent_rotation()`.

| | |
| --- | --- |
| Function | `.direction_density()` in [R/prior-allocation.R](../../R/prior-allocation.R) |
| Refers to | [`.shifted_axis()`](dot-shifted_axis.md) |
| Referred to by | [`.shifted_axis()`](dot-shifted_axis.md) |
| Name also occurs in | `.prior_pdf()` |

## Model and estimand of a projected fraction

Let two Gaussian coefficients have variances $`u,1-u`$ and correlation
$`r`$, drawn from independent share and correlation priors. For a unit
row $`(a,b)`$ the target is the variance of their linear combination,

```math
Q=b^2+\delta u+C r\sqrt{u(1-u)},\qquad \delta=a^2-b^2,\quad C=2ab.
```

## Derivation

**Step 1.** For continuous $`r`$, solve for $`r=(q-b^2-\delta u)/(C v)`$
with $`v=\sqrt{u(1-u)}`$. Its absolute derivative in $`q`$ is
$`1/(|C|v)`$. Using $`\delta^2+C^2=1`$, the support condition
$`|r|\le1`$ becomes

```math
(u-b^2-\delta q)^2\le C^2 q(1-q).
```

Put `h` $`=\sqrt{q(1-q)}`$ and $`u=b^2+\delta q+|C|h(2x-1)`$.
Then `density` integrates $`2h f_U(u)f_R(r)/v`$ over $`0<x<1`$.
A bound of the share, or of the correlation (the roots of step 3),
inside this interval splits it, since the integrand jumps there.

**Step 2.** For uniform priors on the share and correlation the integral is
$`[\arcsin(2u-1)]_{u_-}^{u_+}/(2|C|)`$. With
$`\theta=\arccos |2q-1|`$ and $`\phi=\arccos|\delta|`$,
the transformed endpoints are, up to reflection,
$`\cos(\phi+\theta),\cos(\phi-\theta)`$. Thus the density is
$`\min(\theta,\phi)/|C|`$. On either edge `.direction_nodes()` uses
$`q=\sin^2(\theta/2)`$ or its complement, with
$`|dq|=\sin(\theta)d\theta/2`$. The middle width is $`|\delta|`$.

**Step 3.** For fixed correlation put `slope` $`=d=Cr`$, `value` $`=y=2q-1`$
and $`z=2u-1`$. Squaring $`y-\delta z=d\sqrt{1-z^2}`$ gives

```math
z_\pm=\frac{\delta y\pm d\sqrt{\delta^2+d^2-y^2}}{\delta^2+d^2}.
```

Retain only roots with the original sign. Sum $`f_U((z+1)/2)`$
divided by $`|\delta-dz/\sqrt{1-z^2}|`$ over these roots.
For zero slope use the affine inverse or a constant variance.

**Step 4.** General nodes cross the two independent laws. Evaluate the variance as
$`(a\sqrt u+b r\sqrt{1-u})^2+b^2(1-u)(1-r^2)`$.

## What must not change

Retain the covariance cross term and both admissible roots. A constant projection is a point.

## Decisions

None recorded

## Checks

* `maths/checks/prior-variance.wl`
* `maths/checks/prior-variance-identities.wl`
* `tests/testthat/test-maths-prior-variance.R`
* `tests/testthat/test-maths-prior-variance-identities.R`
* `tests/testthat/test-graphics.R`
