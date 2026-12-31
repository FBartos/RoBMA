<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A share within a retained set of components

Provides the beta prior and the replacement map for allocation tests and density calculations.

| | |
| --- | --- |
| Function | `.allocation_share()` in [R/scalar-case.R](../../R/scalar-case.R) |
| Refers to | [`.independent_share()`](dot-independent_share.md) |
| Referred to by | [`.allocation_cases()`](dot-allocation_cases.md), [`.block_target()`](dot-block_target.md), [`.component_scale_local_target()`](dot-component_scale_local_target.md), [`.independent_share()`](dot-independent_share.md), [`.random_prior()`](dot-random_prior.md), [`.split_values()`](dot-split_values.md) |
| Name also occurs in | `.allocation_cases()`, `.block_target()`, `.component_scale_local_target()`, `.scalar_quantity()` |

## Model and estimand of a grouped variance share

At one split let $`W\sim\operatorname{Dirichlet}(\alpha)`$ be the
fitted variance proportions. For selected indices $`S`$ within eligible
indices $`E`$, set $`O=E\setminus S`$ and $`W_A=\sum_{i\in A}W_i`$.
The target is $`U=W_S/W_E`$ on positive retained variance.

## Derivation

**Step 1.** Write $`W_i=G_i/\sum_jG_j`$ with independent unit-rate gamma
variables of shapes $`\alpha_i`$. The sums over `selected` and `other`
are independent gammas of shapes $`a,b`$ given by the respective sums.
Substituting $`G_S=ut,G_O=(1-u)t`$ gives Jacobian $`t`$ and density

```math
\frac{u^{a-1}(1-u)^{b-1}}{B(a,b)}\frac{t^{a+b-1}e^{-t}}{\Gamma(a+b)}.
```

Thus the beta coordinate is independent of the total and the relative
weights within either group.

**Step 2.** Decode sticks $`v_i`$ by $`W_i=v_i\prod_{k<i}(1-v_k)`$ with
the last weight equal to the remainder. For independent half-normal
axes use squared SDs directly by [`.independent_share()`](dot-independent_share.md).

**Step 3.** To impose `share` $`u`$, multiply the selected weights by
$`W_Eu/W_S`$ and the others in $`E`$ by $`W_E(1-u)/W_O`$.
Recover SDs by square roots or sticks by
$`v_i=W_i/\sum_{k\ge i}W_k`$. A single reversed stick takes $`1-u`$.

## What must not change

Preserve outside weights, group ratios and total variance. Keep unused
sticks when the remaining mass vanishes.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prior-variance.R`
* `tests/testthat/test-explicit-sd.R`
