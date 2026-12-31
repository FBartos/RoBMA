<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Probability in an interval of a product of fractions

Integrates the product law for [`.beta_product_probability()`](dot-beta_product_probability.md). The node helper represents the same law over its full support.

| | |
| --- | --- |
| Function | `.beta_product_interval_mass()` in [R/hypothesis-allocation.R](../../R/hypothesis-allocation.R) |
| Refers to | [`.beta_product_probability()`](dot-beta_product_probability.md) |
| Referred to by | [`.beta_product_probability()`](dot-beta_product_probability.md), [`.integrated_values()`](dot-integrated_values.md) |
| Name also occurs in | `.beta_product_probability()` |

## Model and estimand of the mass of a product interval

Let $`U=\prod_i U_i`$ for independent $`U_i\sim\operatorname{Beta}(a_i,b_i)`$.
The required mass is $`\int_l^h f_U(u)\,du`$. Equivalently, for
$`S=-\log U`$, integrate $`f_S`$ from $`-\log h`$ to $`-\log l`$.

## Derivation

**Step 1.** After `.reduce_beta_shapes()` use a beta CDF difference for one factor or
a gamma CDF difference for identical $`b_i=1,a_i=a`$ as derived in
[`.beta_product_probability()`](dot-beta_product_probability.md). Otherwise pass the shapes and nodes to
`BayesTools::bt_beta_product_log_pdf()`, with `log_scale` true for $`S`$.

**Step 2.** Differentiating $`\log B(a_i+t,b_i)`$ at zero gives

```math
\mu_S=\sum_i[\psi(a_i+b_i)-\psi(a_i)],\qquad v_S=\sum_i[\psi_1(a_i)-\psi_1(a_i+b_i)].
```

Gamma quantiles with shape $`\mu_S^2/v_S`$ and rate
$`\mu_S/v_S`$ only place panel boundaries alongside geometric cuts.

**Step 3.** The orthonormal Legendre recurrence has off-diagonals
$`j/\sqrt{4j^2-1}`$ in `J` plus its transpose. Shift eigenvalues to
$`[0,1]`$ by $`x=(1+\lambda)/2`$. Halving the interval cancels
the original weight factor two, leaving squared first eigenvector entries.

**Step 4.** On a panel of width $`w`$, measure distance from an endpoint by
$`w x^p`$. Multiply each density by $`wp\,x^{p-1}`$. Use the log coordinate near one.
The adaptive fallback integrates panels separately. `.beta_product_nodes()`
uses both half intervals and normalizes after checking total mass, or
transforms gamma quantiles directly for identical power laws.

## What must not change

The gamma fit for knots must not replace the product density.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prior-variance.R`
