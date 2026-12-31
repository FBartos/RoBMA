<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Zero limit along a nested variance path

Combines independent fractions without duplicating an ancestor.

| | |
| --- | --- |
| Function | `.multi_split_zero_density()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.law_inv_moment()`](dot-law_inv_moment.md), [`.split_zero_density()`](dot-split_zero_density.md) |
| Referred to by | [`.scalar_prior()`](dot-scalar_prior.md), [`.secondary_probability()`](dot-secondary_probability.md), [`.select_varying_split()`](dot-select_varying_split.md), [`.split_zero_density()`](dot-split_zero_density.md) |
| Name also occurs in | `.allocated_sd()`, `.beta_product_probability()`, `.beta_product_scale_density()`, `.deep_probability()`, `.scalar_prior()`, `.secondary_probability()` |

## Model and estimand of a product endpoint

In one continuous prior branch the reported size is
$`Y=T^p\prod_j U_j^{p/2}`$ for independent oriented fractions
and independent positive root $`T=b+kR`$ or fixed $`T>0`$.
Return the right density limit at zero for SD or variance.

## Derivation

**Step 1.** As in [`.split_zero_density()`](dot-split_zero_density.md), `exps` contains $`a_T/p`$
and $`2\alpha_j/p`$. A fixed positive root has infinite order.
At a regular affine zero $`r_0=-b/k`$ the root density is
$`f_R(r_0)/|k|`$, with order one.

**Step 2.** For two factors of orders $`a,b`$, the near-zero part of the
product integral is proportional to
$`y^{a-1}\int_{y/\epsilon}^{\epsilon}u^{b-a-1}\,du`$.
For unequal orders the smaller power dominates. Equality adds
a logarithm. Repeating gives order `lead`, the minimum, with
a log factor of degree `mult` minus one for a repeated minimum.
Return infinity below one or at a repeated one, and zero above one.

**Step 3.** For unique order one, condition on every other factor. Their
reciprocal moments exist. Independence gives, with $`F_m`$
the leading factor,

```math
f_Y(0+)=f_{F_m}(0+)\prod_{j\ne m}\mathrm E[F_j^{-1}].
```

Use the root limit or $`(2/p)C_m`$ for the leading share.
`inv_moment_split` uses the Beta ratio or integrates the oriented
density against $`u^{-p/2}`$. Use [`.law_inv_moment()`](dot-law_inv_moment.md) for a
moving nonleading root or $`T^{-p}`$ for a fixed one.

## What must not change

A tied order one gives a divergent density. Preserve the distinction
between a fixed root and a random root with positive lower support.

## Decisions

None recorded

## Checks

`maths/checks/density-scalar-tests.wl`, `tests/testthat/test-maths-scalar-tests.R`
and `tests/testthat/test-milestone6-allocations.R`.
