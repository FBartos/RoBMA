<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Ordered density integrated over total and share

[`.ordinate_plan()`](dot-ordinate_plan.md) uses this conditional density at an offset, a nonzero
residual or a bounded endpoint of an ordered effect.

| | |
| --- | --- |
| Function | `.ordered_joint_tu_plan()` in [R/density-joint-tu.R](../../R/density-joint-tu.R) |
| Refers to | [`.ordered_2val_endpoint_corners()`](dot-ordered_2val_endpoint_corners.md), [`.ordered_2val_target_t_nodes()`](dot-ordered_2val_target_t_nodes.md), [`.ordered_inv_t_nodes()`](dot-ordered_inv_t_nodes.md), [`.ordered_prior_t_nodes()`](dot-ordered_prior_t_nodes.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.ordinate_result()`](dot-ordinate_result.md), [`.row_pure_gaussian_info()`](dot-row_pure_gaussian_info.md) |
| Referred to by | [`.ordered_2val_target_t_nodes()`](dot-ordered_2val_target_t_nodes.md), [`.ordered_inv_t_nodes()`](dot-ordered_inv_t_nodes.md), [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Name also occurs in | `.ordinate_plan()` |

## Model and estimand of the total and share integral

Given the active component, the signed total $`T`$ has density $`f_T`$
and independent shares $`P \sim \mathrm{Dirichlet}(\alpha)`$ give
increments $`T P_j`$. The target is the continuous posterior density of
$`D+T c^\top P`$ at $`D+y`$. Fix the offset $`D`$, other parameters
and relative shares within two groups at a posterior draw. Let $`L(t,u)`$
be the fitted data likelihood with total $`t`$ and group mass $`u`$.
Average the normalized conditional densities over these nuisance draws.

## Derivation

**Step 1.** Sum the independent unit-rate Gamma variables underlying the Dirichlet
within `I1` and `I0`. Their shapes are `A` and `B`. Dividing the first
sum by the grand sum gives $`U \sim \mathrm{Beta}(A,B)`$, independent of
both normalized groups. With padded proportions `w1_mat` and `w0_mat`,

```math
P(u)=w_0+u(w_1-w_0), \qquad S(u)=c^\top P(u)=s_0+hu.
```

For a one-sign zero, group all nonzero weights together, giving
$`s_0=0,h=c^\top w_1`$ even for negative weights. Otherwise use
the two sorted weights $`c_0<c_1`$ and $`s_0=c_0,h=c_1-c_0`$.

**Step 2.** Write $`b_{A,B}(u)=u^{A-1}(1-u)^{B-1}/\mathrm{B}(A,B)`$.
The joint posterior is $`f_T(t)b_{A,B}(u)L(t,u)/Z`$, where

```math
Z=\int f_T(t)\int_0^1 b_{A,B}(u)L(t,u)\,du\,dt.
```

Replacing every shared allocation gives the predictor
$`\eta_{\rm base}+t s_{t0}+u s_{u0}+tu s_{tu}`$. The analogous
`sc_t0`, `sc_u0`, `sc_tu` shift the log SD. `BayesTools::bt_contributions()`
supplies location terms from the model and draws when they can
be removed before adding these slopes.

**Step 3.** Solve $`y=tS(u)`$ for $`u_y=(y/t-s_0)/h`$.
The density is $`N(y)/Z`$, with [`.ordered_2val_target_t_nodes()`](dot-ordered_2val_target_t_nodes.md) supplying
the measure before multiplication by the likelihood for nonzero targets.

```math
N(y)=\int_{0<u_y<1} f_T(t)b_{A,B}(u_y)L(t,u_y)\frac{dt}{|th|}.
```

**Step 4.** At a mixed-sign zero use `u_eval` inside the interval. At a one-sign
boundary $`A=1`$, so $`b_{1,B}(0)=B`$. Keep only totals whose
$`th`$ points to the requested side. With two sides, [`.ordinate_result()`](dot-ordinate_result.md)
reports their mean only if the limits are compatible. [`.ordered_inv_t_nodes()`](dot-ordered_inv_t_nodes.md)
integrates $`f_T(t)/|t|`$ on each selected side. At a nonzero extreme
sum $`\exp(\mathrm{log\_f\_end})L(t_e,u_e)`$ over matching corners
from [`.ordered_2val_endpoint_corners()`](dot-ordered_2val_endpoint_corners.md) to obtain the numerator.

**Step 5.** Component-specific scales on this allocation are unsupported. A shared
log SD uses the full likelihood at the updated scale. Otherwise a row
accepted by [`.row_pure_gaussian_info()`](dot-row_pure_gaussian_info.md) with uniform $`U`$ admits a
closed inner integral. Subtract `d_eta0` from the base residuals to
get $`r`$ at $`(t,0)`$.
With precision matrix $`H`$ and slope `su_t` equal to $`s`$, set
$`a=s^\top Hs,b=r^\top Hs`$. Completing the square gives

```math
\int_0^1 L(t,u)\,du=L(t,0)e^{b^2/(2a)}\sqrt{2\pi/a}\Pr[0<N(b/a,1/a)<1].
```

`.log_norm_01_mass()` evaluates the probability. For negligible `a_u`
use the constant limit. The general rule pairs [`.ordered_prior_t_nodes()`](dot-ordered_prior_t_nodes.md)
with `BayesTools::bt_beta_quad_nodes()` for shapes `A`, `B`, using
posterior quantiles as extra knots.

**Step 6.** Check the relative change in the density and the integrated masses
as the quadrature orders increase.

## What must not change

Use the same nuisance draw in both integrals. The inverse Jacobian occurs
once in the numerator. Each side uses the full normalizer.
Build a plan per residual or matched endpoint. The inverse reads
`t_vec` only to select a side or the paired mean at a two-sided zero.

## Decisions

None recorded

## Checks

`maths/checks/ordered-density.wl` and `tests/testthat/test-maths-ordered-tests.R`.
