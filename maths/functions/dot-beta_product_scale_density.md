<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Continuous density of an allocated scale

Evaluates prior curves and point ordinates for [`.beta_product_probability()`](dot-beta_product_probability.md).

| | |
| --- | --- |
| Function | `.beta_product_scale_density()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.beta_product_probability()`](dot-beta_product_probability.md), [`.beta_product_scale_upper_density()`](dot-beta_product_scale_upper_density.md) |
| Referred to by | [`.allocated_sd()`](dot-allocated_sd.md), [`.beta_product_probability()`](dot-beta_product_probability.md) |
| Name also occurs in | `.beta_product_scale_density_one()`, `.prior_pdf()` |

## Model and estimand of the density after independent variance splits

For an affine continuous root $`T=b+aR\ge0`$ independent of beta
fractions $`U_i`$, the SD is $`Y=T\sqrt{\prod_i U_i}`$.
We require its normalized prior density at each requested $`x`$.

## Derivation

**Step 1.** Put $`S=-\sum_i\log U_i`$. At fixed $`s`$, invert
$`x=t e^{-s/2}`$ to `t_raw` $`=xe^{s/2}`$. Hence

```math
f_Y(x)=\int_{s_l}^{s_h}e^{s/2} f_T(xe^{s/2})f_S(s)\,ds,\qquad f_T(t)=f_R((t-b)/a)/|a|.
```

**Step 2.** For $`x>0`$ and root support $`[L,H]`$, `s_lo` is zero if
$`L\le x`$, otherwise $`2\log(L/x)`$. `s_hi` is $`2\log(H/x)`$.
Map root quantiles from `BayesTools::bt_quantile()` through the same
log ratio for integration cuts. `BayesTools::bt_cdf()` at the inverse
root cutoff locates extra quantiles in a short tail.

**Step 3.** Pass reduced shapes and pooled `s` nodes to
`BayesTools::bt_beta_product_log_pdf()` with `log_scale` true.
Add the root log density, $`s/2`$ and log quadrature weight.
Endpoint distances $`w u^q`$ have derivative $`wq u^{q-1}`$.
Beyond `finite_cap` add $`2u/(1-u)`$ with derivative
$`2/(1-u)^2`$. Sum separately for each evaluation point.

**Step 4.** Compare orders and retry unresolved integrals adaptively. At zero use
the split density limits. At a finite upper bound use
[`.beta_product_scale_upper_density()`](dot-beta_product_scale_upper_density.md).

## What must not change

A density in negative log fraction already includes the fraction's
Jacobian. Keep the separate root Jacobian $`e^{s/2}`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prior-variance.R`
