<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration along a nonzero product level

[`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md) multiplies these weights by the likelihood.

| | |
| --- | --- |
| Function | `.ordered_2val_target_t_nodes()` in [R/density-ordered-support.R](../../R/density-ordered-support.R) |
| Refers to | [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md) |
| Referred to by | [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md) |
| Name also occurs in | `.ordered_joint_tu_plan()` |

## Model and estimand of the nonzero numerator measure

For independent $`T\sim f_T`$, $`U\sim\mathrm{Beta}(A,B)`$ and
$`Y=T(c_0+hU)`$ with $`h=c_1-c_0>0`$, integrate a function
$`g(t,u)`$ against the joint prior density of $`T,Y`$ at fixed
nonzero $`Y=y`$. With the data likelihood for $`g`$, this gives
the unnormalized conditional posterior ordinate.

## Derivation

**Step 1.** Split the support of the total by sign. Intersect each part with
$`c_0<y/t<c_1`$ to get `ivs`. Since $`u=(y/t-c_0)/h`$,
the integral on their union is

```math
\int_{\rm ivs}g(t,u)\frac{f_T(t)u^{A-1}(1-u)^{B-1}}{|t|h\,\mathrm{B}(A,B)}\,dt.
```

**Step 2.** Split at `BayesTools::bt_quantile()` values of `law_T`, mapped beta
quantiles, geometric knots and `extra_t`. `BayesTools::bt_gl_rule()`
supplies unit nodes and weights of order `n_gl`. Scale weights by
panel width, evaluating `BayesTools::bt_log_density()` at each total.
A tail $`t=c\pm s(1-x)/x`$ contributes $`s/x^2`$ in absolute measure.

**Step 3.** At a finite end, `BayesTools::bt_law_end_asymp()` gives the total
order $`q`$ and constant $`C_T`$ on that side. The beta order
$`p`$ is $`A`$ at zero and $`B`$ at one. Use order one and
the local density for an interior factor. At a share boundary

```math
C_U=(|y|/(t_e^2h))^{p-1}/\mathrm{B}(A,B),
```

because $`|du/dt|=|y|/(t^2h)`$. The measure grows as distance
raised to $`k-1`$, where `pow` is $`k=p+q-1`$.
For a finite positive limiting likelihood the integral near this end
is finite exactly when $`k>0`$. It diverges logarithmically at
$`k=0`$ and as a power for $`k<0`$, even if quadrature returns
a finite sum.

**Step 4.** For $`0<k<1`$ map $`|t-t_e|=\Delta z^{1/k}`$ with `del`
equal to $`\Delta`$. The Jacobian is $`\Delta z^{1/k-1}/k`$.
Its product with the density tends to
$`C_T C_U\Delta^k/(|t_e|hk)`$, used in `log_small_const`.

## What must not change

Sum both admissible signs. Keep the product Jacobian separate from
the integration coordinate derivative.

## Decisions

None recorded

## Checks

`maths/checks/ordered-density.wl` and `tests/testthat/test-maths-ordered-tests.R`.
