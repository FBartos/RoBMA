<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Shares from independently declared coefficient SDs

Supplies the prior for [`.axis_prior()`](dot-axis_prior.md), `.axis_target()` and a rotated correlation.

| | |
| --- | --- |
| Function | `.independent_share()` in [R/scalar-blocks.R](../../R/scalar-blocks.R) |
| Refers to | [`.allocation_share()`](dot-allocation_share.md), [`.axis_prior()`](dot-axis_prior.md) |
| Referred to by | [`.allocation_share()`](dot-allocation_share.md), [`.axis_prior()`](dot-axis_prior.md) |
| Name also occurs in | `.axis_fields()`, `.axis_prior()`, `.axis_target()`, `.rotated_correlation()` |

## Model and estimand of an independent axis share

For a Gaussian random block with fitted SDs $`S_1,\ldots,S_p`$, set
$`T=\sum_j S_j^2`$. When $`T>0`$, the fitted variance share is
$`U_j=S_j^2/T`$. Relative to the root mean square SD, the SD and
variance multipliers are $`\sqrt{pU_j}`$ and $`pU_j`$.

## Derivation

**Step 1.** Fixed SDs give the ratio directly unless all vanish. For independent
half-normal SDs of common scale $`\sigma`$, the map $`x=s^2`$
divides the doubled normal density by $`2\sqrt{x}`$, giving

```math
f_X(x)=\frac{e^{-x/(2\sigma^2)}}{\sqrt{2\pi\sigma^2 x}},\qquad x>0.
```

**Step 2.** These gamma variables have common rate $`1/(2\sigma^2)`$.
By [`.allocation_share()`](dot-allocation_share.md), `index` therefore has the
$`\operatorname{Beta}(1/2,(p-1)/2)`$ law independently of
$`T\sim\operatorname{Gamma}(p/2,1/(2\sigma^2))`$.

**Step 3.** `.axis_target()` attaches the replacement groups to the share or uses
a fixed $`\sqrt p`$ times its square root. For a physical SD use the
actual axis prior, mixture membership and absolute diagonal basis factor.
Square the result for variance.

## What must not change

These are derived proportions. Unequal scales do not justify the same beta law.

## Decisions

None recorded

## Checks

* `tests/testthat/test-explicit-sd.R`
* `tests/testthat/test-maths-m5.R`
