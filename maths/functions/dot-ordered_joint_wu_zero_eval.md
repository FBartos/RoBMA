<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Zero density for ordered effects sharing an allocation

[`.ordinate_plan()`](dot-ordinate_plan.md) uses this integral when all contrasts vanish on a
common group of increments.

| | |
| --- | --- |
| Function | `.ordered_joint_wu_zero_eval()` in [R/density-joint-wu.R](../../R/density-joint-wu.R) |
| Refers to | [`.ordered_prior_t_nodes()`](dot-ordered_prior_t_nodes.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.row_pure_gaussian_info()`](dot-row_pure_gaussian_info.md) |
| Referred to by | [`.coordinate_row_laws()`](dot-coordinate_row_laws.md), [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Name also occurs in | `.ordinate_plan()` |

## Model and estimand of the shared zero density

Given the gates and mixture choices, let moving totals $`T_j`$ have
independent densities $`f_j`$ and let $`P\sim\mathrm{Dirichlet}(\alpha)`$
be their common independent allocation. Other totals stay fixed.
The target at the offset is the continuous posterior density at zero of
$`Y=\sum_j T_j c_j^\top P`$. Condition on the remaining parameters,
relative shares and complementary total coordinates. The marginal density
averages these normalized conditionals over their posterior law.

## Derivation

**Step 1.** Group the increments used by any contrast into `I1` and the others
into `I0`. Dirichlet aggregation gives independent relative shares
$`w_1,w_0`$ (padded by zeros) and $`U\sim\mathrm{Beta}(A,B)`$.
Then $`P=w_0+U(w_1-w_0)`$ and `s_tilde` has entries
$`s_j=c_j^\top w_1`$, so $`Y=UW`$ with $`W=s^\top T`$.

**Step 2.** On the moving indices `mv_idx` set $`d_j=s_j/\sum_{k\in M}s_k^2`$
and elsewhere set $`d_j=0`$. Thus $`s^\top d=1`$. Hold
`T_zero` equal to $`T-dW`$ fixed. The line $`T(w)=T_0+dw`$
has constant volume factor which cancels in the conditional density.
Intersect the prior intervals along this line to obtain `w_lo`, `w_hi`.
`BayesTools::bt_log_density()` evaluates each active law at its new total.

**Step 3.** Write $`F(w)=\prod_{j\in M} f_j(T_{0j}+d_j w)`$. In the fitted data
likelihood $`L(w,u)`$, replace all shared increments by
$`T_j(w)P(u)`$. Expanding yields `eta_00` plus
$`u\eta_{01}+w(s_{w0}+u s_{w1})`$ and analogous shifts on log SD.
With $`b_{A,B}`$ the normalized beta density, the joint posterior is

```math
p(w,u\mid\cdot)=F(w)b_{A,B}(u)L(w,u)/Z,\quad Z=\int_0^1 b_{A,B}(u)\int_{w_{\rm lo}}^{w_{\rm hi}} F(w)L(w,u)\,dw\,du.
```

**Step 4.** Substitute $`w=y/u`$. At zero the Jacobian is $`1/u`$.
Dividing the beta density by $`u`$ lowers its first shape by one.
The beta function ratio is `exp(log_inv_u_const)`, giving

```math
p_Y(0\mid\cdot)=\frac{F(0)}{Z}\frac{A+B-1}{A-1}\int_0^1 b_{A-1,B}(u)L(0,u)\,du,\qquad A>1.
```

Replace this average by a single evaluation only when the location
and log SD slopes in $`u`$ both vanish at $`w=0`$.

**Step 5.** Component-specific scales on this allocation are unsupported. A shared
log SD requires the full likelihood at the updated scale. The closed
line integral requires no scale unit on this allocation, a row accepted by
[`.row_pure_gaussian_info()`](dot-row_pure_gaussian_info.md) and untruncated Normal priors on all
moving totals. At fixed $`u`$ write
$`r`$ for residuals at zero, $`H`$ for their weighted precision and
$`x=s_{w0}+u s_{w1}`$. Expanding the log kernel in $`w`$ gives

```math
a=\sum_{j\in M}d_j^2/\sigma_j^2+x^\top Hx,\quad b=\sum_{j\in M}d_j(\mu_j-T_{0j})/\sigma_j^2+x^\top Hr.
```

Completing the square gives `exp(log_Zw)` equal to
$`F(0)L(0,u)\sqrt{2\pi/a}\exp(b^2/(2a))`$, with `prec` and `rhs` equal to $`a,b`$.

**Step 6.** Otherwise a single moving total uses [`.ordered_prior_t_nodes()`](dot-ordered_prior_t_nodes.md) and
$`dw=|s_j|\,dt`$ in absolute measure. Several use `BayesTools::bt_gl_rule()`
on panels of width $`\Delta`$ with weight multiplier $`\Delta`$,
and tails $`w=c\pm h(1-x)/x`$ with multiplier $`h/x^2`$.
`BayesTools::bt_beta_quad_nodes()` uses the two shape pairs above with
extra share quantiles. Compare densities and integrated masses across
quadrature orders. The reported maximum skips infinite row errors
for both new and cached evaluations.

## What must not change

Use one common share even for nonproportional contrasts. Fixed totals
contribute to `W_cur`. Only the numerator uses the shifted beta law.

## Decisions

None recorded

## Checks

`maths/checks/ordered-density.wl`, `maths/checks/ordered-density-branches.wl`,
`tests/testthat/test-maths-ordered-tests.R` and `tests/testthat/test-maths-ordered-tests-branches.R`.
