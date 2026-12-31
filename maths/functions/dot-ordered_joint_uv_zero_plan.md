<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Ordered density with three groups of increments

[`.ordinate_plan()`](dot-ordinate_plan.md) integrates mixed-sign contrasts at zero or an interior
point and three-weight contrasts at a nonzero support extreme.

| | |
| --- | --- |
| Function | `.ordered_joint_uv_zero_plan()` in [R/density-joint-uv.R](../../R/density-joint-uv.R) |
| Refers to | [`.conditional_loglik()`](dot-conditional_loglik.md), [`.ordered_inv_t_nodes()`](dot-ordered_inv_t_nodes.md), [`.ordered_prior_t_nodes()`](dot-ordered_prior_t_nodes.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.row_pure_gaussian_info()`](dot-row_pure_gaussian_info.md) |
| Referred to by | [`.ordered_inv_t_nodes()`](dot-ordered_inv_t_nodes.md), [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Name also occurs in | `.ordinate_plan()` |

## Model and estimand of the nested share integral

The signed total $`T`$ and shares $`P\sim\mathrm{Dirichlet}(\alpha)`$
are independent under the active prior. The target is the continuous
posterior density of $`D+T c^\top P`$ at $`D+y`$. Hold the offset
$`D`$, other parameters and within-group proportions fixed in a posterior
row. Use $`dG(t)=f_T(t)dt`$ when integrating the total and unit mass
at the sampled total when conditioning on it. Average the resulting
conditional densities over the remaining posterior draws.

## Derivation

**Step 1.** Sum the concentrations for positive, negative and zero weights to get
$`a,b,c_0`$ (`A_pos`, `A_neg`, `A0`). Independent Gamma group sums
give the combined nonzero share $`U\sim\mathrm{Beta}(a+b,c_0)`$
and the positive fraction within it $`V\sim\mathrm{Beta}(a,b)`$,
independently. If there are no zeros, set $`U=1`$. Using padded
within-group proportions from `norm_sub_row` gives

```math
P(u,v)=w_0+u(w_--w_0)+uv(w_+-w_-).
```

Set $`p=c^\top w_+, n=-c^\top w_-, h=p+n`$ (`s_pos`, `s_neg`, `s_tot`).
Then $`Y=T c^\top P=TU(hV-n)`$.

**Step 2.** Let $`L(t,u,v)`$ be the data likelihood replacing the allocation
in every shared unit. With normalized beta densities $`b_U,b_V`$,
the joint posterior measure is $`L\,dG\,b_Udu\,b_Vdv/Z`$, where

```math
Z=\int\int_0^1\int_0^1 L(t,u,v)b_V(v)b_U(u)\,dv\,du\,dG(t).
```

Substitute $`v_y=(n+y/(tu))/h`$. The density is $`N(y)/Z`$ with

```math
N(y)=\int\int_{0<v_y<1} L(t,u,v_y)b_V(v_y)b_U(u)\frac{du\,dG(t)}{|t|uh}.
```

Unit mass at one replaces $`b_U(u)du`$ throughout when `has_zero` is false.

**Step 3.** At zero, `v0` is $`n/h`$. For random $`U`$, `log_inv_u` uses

```math
b_U(u)/u=\frac{a+b+c_0-1}{a+b-1}b_{a+b-1,c_0}(u).
```

This requires $`a+b>1`$. The total needs finite inverse absolute
moment. For zero order $`1<r\le 2.5`$, [`.ordered_inv_t_nodes()`](dot-ordered_inv_t_nodes.md)
integrates both signs in the numerator and [`.ordered_prior_t_nodes()`](dot-ordered_prior_t_nodes.md)
supplies the denominator. For higher orders divide by the sampled
$`|t|`$ inside the row density.

**Step 4.** For a nonzero target hold `tk` fixed and set $`z=y/t`$. With no
zero weights use $`u=1,v_y=(n+z)/h`$. Outside $`0<v_y<1`$ the
contribution is zero. Inside, divide $`b_V(v_y)L(t,1,v_y)/(|t|h)`$
by $`\mathrm{E}_V[L(t,1,V)]`$.

**Step 5.** For $`c_0>0,z>0`$, let $`m=z/p`$ (`u_min`) and
$`u=m+(1-m)x`$. The row contributes
zero for $`m\ge1`$. Otherwise $`uv_y=(nu+z)/h`$ and
$`u(1-v_y)=p(1-m)x/h`$. Cancelling the powers of $`u`$
gives the numerator measure `exp(lw_n)` before quadrature,

```math
\frac{\mathrm{B}(b,c_0)(1-m)^{b+c_0-1}}{|t|h\,\mathrm{B}(a+b,c_0)\mathrm{B}(a,b)}\left(\frac{p}{h}\right)^{b-1}\left(\frac{nu+z}{h}\right)^{a-1} b_{b,c_0}(x)\,dx.
```

For negative $`z`$ interchange $`p,n`$ and $`a,b`$ and use
$`-z`$ in this measure. Evaluate the original likelihood at `v_n`.

**Step 6.** For an endpoint regroup low, middle and high weights as zero, negative
and positive groups respectively. Integrate the full prior for `log_Z`.
For `log_N` sum each matching `.ordered_3val_endpoint_corners()` density
times the likelihood at its total and $`(u,v)=(0,0)`$ or $`(1,1)`$.

**Step 7.** Replacing the increments expands the predictor and log SD in
$`q=(u,uv,t,tu,tuv)^\top`$, folding in `tk` when fixed.
`BayesTools::bt_contributions()` can isolate unaffected location terms
from the model and draws. With no scale unit on this allocation and a
row accepted by [`.row_pure_gaussian_info()`](dot-row_pure_gaussian_info.md), the slope matrix `S_mat`,
residual $`r`$ and weighted precision $`H`$ give

```math
\log L=\ell_0+q^\top S^\top Hr-q^\top S^\top HSq/2.
```

`quad_in_t` collects the constant, linear and quadratic terms.
Other rows use [`.conditional_loglik()`](dot-conditional_loglik.md) at the updated location and
common log SD. Component-specific scales on this allocation are unsupported.

**Step 8.** `BayesTools::bt_beta_quad_nodes()` takes the indicated shapes and
extra knots from draws. Check the density and integrated masses
across quadrature orders.

## What must not change

Keep the full denominator even when the target restricts the numerator.
The endpoint groups are ordered by value irrespective of sign.
Build a plan per residual or matched endpoint. The inverse uses that
stored target and ignores `t_vec`.

## Decisions

None recorded

## Checks

`maths/checks/ordered-density.wl` and `tests/testthat/test-maths-ordered-tests.R`.
