<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior probabilities of a nested SD

Supplies strict tails and the continuous ordinate for [`.scalar_probability()`](dot-scalar_probability.md).

| | |
| --- | --- |
| Function | `.beta_product_probability()` in [R/hypothesis-allocation.R](../../R/hypothesis-allocation.R) |
| Refers to | [`.beta_product_interval_mass()`](dot-beta_product_interval_mass.md), [`.beta_product_scale_density()`](dot-beta_product_scale_density.md), [`.beta_product_scale_upper_density()`](dot-beta_product_scale_upper_density.md), [`.scalar_probability()`](dot-scalar_probability.md) |
| Referred to by | [`.allocated_sd()`](dot-allocated_sd.md), [`.beta_product_interval_mass()`](dot-beta_product_interval_mass.md), [`.beta_product_scale_density()`](dot-beta_product_scale_density.md), [`.beta_product_scale_upper_density()`](dot-beta_product_scale_upper_density.md), [`.deep_probability()`](dot-deep_probability.md), [`.scalar_probability()`](dot-scalar_probability.md) |
| Name also occurs in | `.deep_probability()`, `.scalar_probability()` |

## Model and estimand of the SD along an allocation path

Within one gate and mixture state, let $`T=b+aR\ge0`$ be the root SD
including fixed multipliers. Independent fractions $`U_i`$ have beta
shapes $`\alpha_i,\beta_i`$. The SD is $`Y=T\sqrt U`$ with
$`U=\prod_i U_i`$. The test needs $`P(Y<x),P(Y>x)`$ and, when
requested, $`f_Y(x)`$. A zero root atom belongs to a separate case.

## Derivation

**Step 1.** Reverse a beta fraction by swapping its shapes. Uniform fractions have
both shapes one. For $`X\sim\operatorname{Beta}(a,b)`$,
$`E[X^z]=B(a+z,b)/B(a,b)`$. Multiplying by the moment for
$`\operatorname{Beta}(a+b,c)`$ cancels the shared gamma factors,
giving $`B(a+z,b+c)/B(a,b+c)`$. Moments determine the law on
$`[0,1]`$, so `.reduce_beta_shapes()` combines these two factors.

**Step 2.** If all reduced fractions are $`\operatorname{Beta}(a,1)`$,
$`P(-\log U_i>s)=e^{-as}`$. Thus $`S=-\log U`$ is gamma
with shape equal to the count and rate $`a`$. Its upper tail gives
the lower product tail.

**Step 3.** For fixed $`T=k>0`$ compare $`U`$ with `u0` $`=(x/k)^2`$.
Use beta or gamma tails when available and [`.beta_product_interval_mass()`](dot-beta_product_interval_mass.md)
otherwise. The density is $`2x f_U((x/k)^2)/k^2`$, using
`BayesTools::bt_beta_product_log_pdf()` at `u0` with the reduced shapes.
At $`x=k`$ put $`B_*=\sum_i\beta_i`$. By the endpoint expansion
in [`.beta_product_scale_upper_density()`](dot-beta_product_scale_upper_density.md) the limit is infinite for
$`B_*<1`$, zero for $`B_*>1`$, and otherwise

```math
\frac{2}{k}\prod_i\frac{\Gamma(\alpha_i+\beta_i)}{\Gamma(\alpha_i)}.
```

**Step 4.** For continuous $`T`$ and a beta or gamma reduction, condition on
$`T`$. Add `base_below` from `BayesTools::bt_law_probability()`
with the root law, `at`, `slope` and `shift`. For $`t>x`$ use
$`s=2\log(t/x)`$, hence $`dt=t\,ds/2`$.

```math
P(Y<x)=F_T(x)+\int_{s\ge0} F_U(e^{-s}) f_T(x e^{s/2})\frac{x e^{s/2}}{2}\,ds.
```

For `above` use only the integral with the complementary tail.

**Step 5.** For other products condition on $`U`$ and average
$`F_T(x/\sqrt u)`$ and its upper tail against $`f_U`$.
Below `u1` $`=(x/t_{\max})^2`$ the whole mass goes below. Above
`u2` $`=(x/t_{\min})^2`$ it goes above, clipping both cuts to support.
Use [`.beta_product_scale_density()`](dot-beta_product_scale_density.md) for the density and the split
limits at zero. Compare quadrature orders and check total mass before
normalizing. Unrequested fields may be placeholders.

## What must not change

Use each independent fraction once, preserve truncation and compute each tail directly.
A path with more than two full beta fractions still supplies a point
density. The general non-beta fallback at this depth supplies regions only.

## Decisions

None recorded

## Checks

* `maths/checks/prior-variance.wl`
* `tests/testthat/test-maths-prior-variance.R`
* `tests/testthat/test-hypothesis-allocations.R`
* `tests/testthat/test-milestone6-allocations.R`
