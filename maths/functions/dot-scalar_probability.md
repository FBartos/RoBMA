<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior density and strict tails within a scalar branch

Evaluates the raw coordinate before the reporting transformation.

| | |
| --- | --- |
| Function | `.scalar_probability()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.beta_product_probability()`](dot-beta_product_probability.md), [`.cpc_target()`](dot-cpc_target.md), [`.deep_probability()`](dot-deep_probability.md), [`.rotation_probability()`](dot-rotation_probability.md), [`.secondary_probability()`](dot-secondary_probability.md), [`.split_zero_density()`](dot-split_zero_density.md) |
| Referred to by | [`.beta_product_probability()`](dot-beta_product_probability.md), [`.cpc_target()`](dot-cpc_target.md), [`.deep_probability()`](dot-deep_probability.md), [`.prior_partition_masses()`](dot-prior_partition_masses.md), [`.rotation_probability()`](dot-rotation_probability.md), [`.scalar_prior()`](dot-scalar_prior.md), [`.secondary_probability()`](dot-secondary_probability.md) |
| Name also occurs in | `.prior_partition_masses()`, `.scalar_prior()` |

## Model and estimand of a scalar prior component

For raw value $`X`$ and threshold `at` $`x`$, return the requested
continuous density and probabilities $`\Pr(X<x)`$, $`\Pr(X>x)`$
and $`\Pr(X=x)`$. For an allocated SD, $`X=T\sqrt U`$ where
the oriented share $`U`$ is independent of root $`T`$.

## Derivation

**Step 1.** A fixed value supplies three indicators and zero density.
`BayesTools::bt_law_probability()` takes a primitive law,
threshold, slope and shift for affine coordinates. `.split_law()`
uses slope and shift $`(-1,1)`$ for complements. Pairwise
correlations use the marginal law from [`.cpc_target()`](dot-cpc_target.md) with
$`(2,-1)`$. `.projected_probability()`, [`.rotation_probability()`](dot-rotation_probability.md)
and `.scale_probability()` handle their distinct joint maps.

**Step 2.** For fixed $`T=k>0`$ and positive $`x`$, compare the share
to $`(x/k)^2`$ and multiply its density by $`2x/k^2`$.
For $`T=kR`$ continuous, condition on $`U=u`$. With
$`s=k\sqrt u`$ this yields

```math
\Pr(X<x)=\int F_R(x/s)f_U(u)\,du,\qquad f_X(x)=\int f_R(x/s) f_U(u)\,du/s.
```

Substitute the upper tail for `above`. `moment` integrates each
quantity between `cuts` at the oriented limits and interior
$`(x/(kr))^2`$ for root-law endpoints $`r`$. Zero uses
[`.split_zero_density()`](dot-split_zero_density.md).

**Step 3.** [`.beta_product_probability()`](dot-beta_product_probability.md) handles eligible Beta products.
Remaining nested cases use [`.deep_probability()`](dot-deep_probability.md) or for two
shares and a fixed root [`.secondary_probability()`](dot-secondary_probability.md).

## What must not change

Only densities acquire the inverse derivative. Keep strict tails
separate from exact equality, including at the support boundaries.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-scalar-tests.R` and `tests/testthat/test-milestone6-allocations.R`.
