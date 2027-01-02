<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Upper limit of an allocated SD density

Supplies one-sided limits for [`.beta_product_probability()`](dot-beta_product_probability.md) and [`.allocated_sd()`](dot-allocated_sd.md).

| | |
| --- | --- |
| Function | `.beta_product_scale_upper_density()` in [R/prior-projection.R](../../R/prior-projection.R) |
| Refers to | [`.allocated_sd()`](dot-allocated_sd.md), [`.beta_product_probability()`](dot-beta_product_probability.md) |
| Referred to by | [`.beta_product_probability()`](dot-beta_product_probability.md), [`.beta_product_scale_density()`](dot-beta_product_scale_density.md) |
| Name also occurs in | `.allocated_sd()`, `.beta_product_probability()`, `.beta_product_scale_density()` |

## Model and estimand of the upper endpoint density

Let $`Y=T\sqrt U`$, where $`T=b+aR`$ has finite upper bound
$`H>0`$ and is independent of the product $`U`$ of beta fractions
of shapes $`\alpha_i,\beta_i`$. We seek $`\lim_{y\uparrow H}f_Y(y)`$
to identify a finite boundary ordinate, a zero or a pole.

## Derivation

**Step 1.** If the root density at distance $`d`$ from its relevant endpoint
behaves as $`C_R d^{g-1}`$, then $`f_T(H-d)\sim C_T d^{g-1}`$
with `coeff` $`C_T=C_R/|a|^g`$. The inverse distance is $`d/|a|`$
and the Jacobian is $`1/|a|`$. A negative slope exchanges endpoints.
A regular positive density has `order` $`g=1`$. At a natural beta
endpoint or gamma zero use the corresponding shape. The helper also
handles Weibull zero, though `prior()` rejects Weibull laws. At a
moment zero of degree $`2k`$, $`g=2k+1`$. The stored zero
coefficient denotes a vanishing upper limit here.

**Step 2.** To retain truncation constants, subtract the log kernel from
`BayesTools::bt_log_density()` at an interior `x0`. The kernels are
$`x^{a_0-1}(1-x)^{b_0-1}`$, $`x^{a_0-1}e^{-\lambda x}`$
and $`x^{k-1}e^{-(x/s)^k}`$ respectively. `.eval_root_log_density_t()`
uses the inverse distance in the beta kernel near the boundary.

**Step 3.** For $`S_i=-\log U_i`$ the density is
$`e^{-\alpha_i s}(1-e^{-s})^{\beta_i-1}/B(\alpha_i,\beta_i)`$.
Near zero convolve the leading powers. Each convolution contributes
$`\int_0^s t^{p-1}(s-t)^{q-1}dt=s^{p+q-1}B(p,q)`$.
With `b_sum` $`B_*=\sum_i\beta_i`$ and $`S=\sum_i S_i`$,

```math
f_S(s)\sim \frac{s^{B_*-1}}{\Gamma(B_*)}\prod_i\frac{\Gamma(\alpha_i+\beta_i)}{\Gamma(\alpha_i)}.
```

**Step 4.** To first order $`H-Y=(H-T)+HS/2`$. Scaling the second term
contributes $`(2/H)^{B_*}`$. Convolve once more to obtain

```math
f_Y(H-d)\sim C_T(2/H)^{B_*}\frac{\Gamma(g)}{\Gamma(g+B_*)}\prod_i\frac{\Gamma(\alpha_i+\beta_i)}{\Gamma(\alpha_i)}\,d^{g+B_*-1}.
```

The sign of `expo` selects infinity, the constant `exp(log_lim)`,
or zero as the exponent goes from negative to positive.

## What must not change

Keep the affine scale power and all beta normalization constants.
A boundary density is distinct from an atom.

## Decisions

None recorded

## Checks

* `maths/checks/prior-variance.wl`
* `tests/testthat/test-maths-prior-variance.R`
