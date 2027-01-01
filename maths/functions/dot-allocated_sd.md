<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of an SD allocated along a path

Constructs continuous laws and atoms for [`.allocation_prior_cases()`](dot-allocation_prior_cases.md) and [`.random_prior()`](dot-random_prior.md).

| | |
| --- | --- |
| Function | `.allocated_sd()` in [R/prior-allocation.R](../../R/prior-allocation.R) |
| Refers to | [`.allocation_prior_cases()`](dot-allocation_prior_cases.md), [`.beta_product_probability()`](dot-beta_product_probability.md), [`.beta_product_scale_density()`](dot-beta_product_scale_density.md), [`.integrated_values()`](dot-integrated_values.md), [`.random_prior()`](dot-random_prior.md), [`.split_zero_density()`](dot-split_zero_density.md) |
| Referred to by | [`.allocation_prior_cases()`](dot-allocation_prior_cases.md), [`.beta_product_scale_upper_density()`](dot-beta_product_scale_upper_density.md), [`.random_prior()`](dot-random_prior.md) |
| Name also occurs in | `.allocation_prior_cases()`, `.block_prior()`, `.prior_request()`, `.random_prior()`, `.shifted_axis()` |

## Model and estimand of an allocated SD and variance

Given root SD $`T`$, fixed SD multiplier $`k>0`$ and independent
variance fractions $`U_i`$, the block has variance $`Y^2=k^2T^2U`$
where $`U=\prod_i U_i`$. The displayed law is that of $`Y=kT\sqrt U`$
or its square under the declared root mixture.

## Derivation

**Step 1.** Skip deterministic unit fractions. For a beta path use the cancellation
in [`.beta_product_probability()`](dot-beta_product_probability.md). For the product of two continuous
fractions $`L,R`$ in the unit interval, conditioning on $`R`$ gives

```math
f_U(u)=\int_u^1 f_L(u/r)f_R(r)\frac{dr}{r}.
```

`.fraction_density()` passes beta shapes and interior points to
`BayesTools::bt_beta_product_log_pdf()`. Otherwise set
$`p=F_R(u)`$, $`r=Q_R(p+(1-p)v)`$. Use `BayesTools::bt_cdf()`,
`BayesTools::bt_quantile()` and `BayesTools::bt_log_density()` on the
respective laws, with weight $`(1-p)/r`$ on the unit interval.

**Step 2.** Multiply `multiplier` by the component's SD factor. A fixed fraction
rescales the root. A positive fixed root gives the square-root map of
the fraction. Either zero gives a point at zero with unchanged mass.
For a positive fixed root and an unreduced product, `.fraction_density()`
returns zero at both endpoints even when the one-sided SD or variance
density is positive or infinite.

**Step 3.** For a continuous root and beta product retain the affine root parameters
for [`.beta_product_scale_density()`](dot-beta_product_scale_density.md) and both SD and variance limits at
zero. With one other fraction $`U`$, split the integral over the fraction at $`m`$,

```math
f_{T\sqrt U}(y)=\int_{u>m}\frac{f_T(y/\sqrt u)}{\sqrt u}dF_U(u)+\int_{t>y/\sqrt m}f_{\sqrt U}(y/t)\frac{dF_T(t)}{t}.
```

`.allocated_density()` integrates each part in the quantiles of its measure, with panels bounded by
quantiles of both laws, so that a narrow or unbounded law is resolved. The limit at zero is that of
[`.split_zero_density()`](dot-split_zero_density.md). At a finite upper bound $`H\sqrt h`$, with densities
$`C_Td^{g-1}`$ of the total and $`C_Ud^{b-1}`$ of the fraction at distance $`d`$ from their
bounds $`H`$ and $`h`$, the density of $`T\sqrt U`$ is of order $`g+b-1`$ in the distance. The limit is zero for
$`g+b>1`$, infinite for $`g+b<1`$, and otherwise
$`C_TC_U(2\sqrt h/H)^b h^{-g/2}\mathrm B(g,b)`$ (`.allocated_upper_density()`). For other
supported paths, and for probabilities, average over nodes of $`\sqrt U`$ by [`.integrated_values()`](dot-integrated_values.md).

**Step 4.** `.square_sd()` squares the external multiplier and the nonnegative
coordinate, cancelling an inner unshifted square root when present.
For $`v>0`$, $`f_{Y^2}(v)=f_Y(\sqrt v)/(2\sqrt v)`$.

## What must not change

Square all scale factors exactly once and keep atoms separate.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
