<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Ordered density conditional on the totals

[`.ordinate_plan()`](dot-ordinate_plan.md) varies one group mass for a fixed-total contrast or
a finite boundary supplied by the allocation.

| | |
| --- | --- |
| Function | `.ordered_share_chart_plan()` in [R/density-merge.R](../../R/density-merge.R) |
| Refers to | [`.conditional_loglik()`](dot-conditional_loglik.md), [`.ordinate_plan()`](dot-ordinate_plan.md), [`.ordinate_result()`](dot-ordinate_result.md) |
| Referred to by | [`.ordinate_plan()`](dot-ordinate_plan.md) |
| Name also occurs in | `.ordinate_plan()` |

## Model and estimand of the conditional share density

Under the ordered prior, shares $`P\sim\mathrm{Dirichlet}(\alpha)`$
multiply signed totals to give increments. At fixed totals, relative
shares and other posterior nuisance coordinates the target is the density
of $`Y=D+Tc^\top P`$. For several totals on one allocation take
$`c=\sum_j T_j c_j`$ (`c_eff_mat`) and $`T=1`$. Average conditionals
over the posterior distribution of the fixed quantities.

## Derivation

**Step 1.** Group the weights above their minimum in `I1`, or all nonzero
weights for a one-sign zero boundary. With `I0` its complement, the
group mass $`U`$ has beta prior with summed shapes `A`, `B`,
independent of the within-group proportions `w1_mat`, `w0_mat`.
Thus $`P(u)=w_0+u(w_1-w_0)`$. Write
$`d_0=c^\top w_0`$ and $`a=c^\top(w_1-w_0)`$ (`d0_vec`, `a_vec`).

**Step 2.** Let $`F,b`$ be the beta CDF and density. For $`q=F(u)`$,
$`dq=b(u)du`$. The kernel on the unit interval is therefore just
$`L(F^{-1}(q))`$. `eval_at_u` updates each shared unit by
$`X_jT_j[P(u)-P_{\rm cur}]`$ in location or log SD before
[`.conditional_loglik()`](dot-conditional_loglik.md) evaluates the fitted data likelihood.
A component-specific scale unit on this allocation is unsupported.

**Step 3.** Solve $`u_*=((y-D)/T-d_0)/a`$. On $`0\le u_*\le1`$,

```math
f(y\mid\cdot)=\frac{L(u_*)b(u_*)}{|Ta|\int_0^1 L(F^{-1}(q))\,dq}.
```

Outside the interval the contribution vanishes. `inverse` returns
`q_val`, the log derivative and the kernel evaluated at the physical
share. `q_cur` keeps the sampled CDF away from numerical endpoints.

**Step 4.** At a one-sign zero with $`A=1`$, use $`u_*=0,b(0)=B`$.
Only the side with sign $`\mathrm{sign}(Ta)`$ receives this row.
For two-sided support the paired mean gives it half weight, subject
to the compatibility check in [`.ordinate_result()`](dot-ordinate_result.md).

## What must not change

Use the same share in every consumer. IWMDE nuisance columns must stay
fixed when the share changes. Keep the beta density in the Jacobian once.
Equal weights within a group project to their common value, but rounding the relative
shares can put an exact endpoint outside the computed support.
With three or more distinct weights, conditioning on proportions above the minimum
can miss a positive marginal density at the opposite extreme.
A singleton IWMDE branch fails because the sample SD of `a_vec` is undefined.

## Decisions

None recorded

## Checks

`maths/checks/ordered-density-branches.wl`, `tests/testthat/test-maths-ordered-tests-branches.R`
and `tests/testthat/test-ordered-levels.R`.
