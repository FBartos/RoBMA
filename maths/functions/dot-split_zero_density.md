<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density at zero after a variance split

Handles fixed and continuous roots and both units of heterogeneity.

| | |
| --- | --- |
| Function | `.split_zero_density()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.law_inv_moment()`](dot-law_inv_moment.md), [`.law_variance_zero_density()`](dot-law_variance_zero_density.md), [`.law_zero_order()`](dot-law_zero_order.md), [`.multi_split_zero_density()`](dot-multi_split_zero_density.md) |
| Referred to by | [`.allocated_sd()`](dot-allocated_sd.md), [`.multi_split_zero_density()`](dot-multi_split_zero_density.md), [`.scalar_prior()`](dot-scalar_prior.md), [`.scalar_probability()`](dot-scalar_probability.md) |
| Name also occurs in | `.allocated_sd()`, `.allocated_zero_density()`, `.beta_product_probability()`, `.beta_product_scale_density()`, `.scalar_prior()`, `.scalar_probability()` |

## Model and estimand of a split endpoint

For independent nonnegative root $`T`$ and oriented share $`U`$,
let $`Y=T^p U^{p/2}`$, with `power` $`p=1`$ for SD and
$`p=2`$ for variance. Seek $`f_Y(0+)`$ in a continuous prior
branch. Let the root and share have orders $`a_T,\alpha`$ as
in [`.law_zero_order()`](dot-law_zero_order.md), and share coefficient $`C_U`$.

## Derivation

**Step 1.** With fixed root $`k>0`$, substitute $`u=y^{2/p}/k^2`$ to obtain

```math
f_Y(y)\sim(2/p)C_U k^{-2\alpha}y^{2\alpha/p-1}.
```

A finite nonzero limit requires $`2\alpha=p`$, giving
$`2C_U/k`$ or $`C_U/k^2`$. A share bounded away from zero
gives zero in this fixed-root case.

**Step 2.** For $`T=kR`$ set $`A=T^p`$, $`B=U^{p/2}`$. Conditional
scaling gives $`f_Y(y)=\int f_A(y/b)f_B(b)\,db/b`$.
The orders are $`a_T/p`$ and $`2\alpha/p`$. A unique order
one below the other gives the density of that factor at zero
times the inverse moment of the other:

```math
f_A(0+)\mathrm E[U^{-p/2}]\quad\text{or}\quad (2/p)C_U\mathrm E[T^{-p}].
```

Use [`.law_variance_zero_density()`](dot-law_variance_zero_density.md) for the squared root and
[`.law_inv_moment()`](dot-law_inv_moment.md) for the inverse moment of `law` before
dividing by $`k^p`$. For other orders see
[`.multi_split_zero_density()`](dot-multi_split_zero_density.md).

**Step 3.** For a full oriented Beta law with shapes $`a,b`$, absorbing
$`u^{-q}`$ into the density gives
$`\mathrm B(a-q,b)/\mathrm B(a,b)`$ for $`a>q`$.
Otherwise integrate `.split_law()` times the inverse power over
the oriented limits. At lower bound zero for SD, substitute
$`u=h t^2`$, giving $`du/\sqrt u=2\sqrt h\,dt`$.

## What must not change

Reverse the Beta shapes for a complement. A zero atom belongs to
a separate branch. Never multiply a zero endpoint density by a
divergent inverse moment to infer the limit.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-astra-final-fixes.R`.
