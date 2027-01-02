<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Nested Gaussian integration by publication group or product

Used by `Event::normalizer_dense()`, `Event::eval_nested_plan()` and proposal rules.

| | |
| --- | --- |
| Function | `rm::sel::Event::nested()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::conditional_ac()`](rm__sel__Event__conditional_ac.md), [`rm::sel::Event::dense()`](rm__sel__Event__dense.md), [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::normal_integral()`](rm__sel__Event__normal_integral.md), [`rm::sel::eval_active_row()`](rm__sel__eval_active_row.md) |
| Referred to by | [`rm::sel::Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md), [`rm::sel::Event::normal_integral()`](rm__sel__Event__normal_integral.md), [`rm::sel::Event::normalizer_cov()`](rm__sel__Event__normalizer_cov.md) |
| Name also occurs in | `.allocation_tree()`, `.average_layout()`, `.bias_code()`, `.publication_product()`, `.random_groups()`, `src/mv_postfit.cpp`, `src/projection.h`, `src/selection_event.h`, `src/selection_exchange.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp` |

## Model and estimand of a nested covariance normalizer

For candidate covariance $`C`$, take units $`u_i=1`$ or the sampling SE.
For independent standard normals $`Z,U_g,\epsilon_i`$, suppose

```math
X_i/u_i=s\mu_i/u_i+aZ+b_{g(i)}U_{g(i)}+d_i\epsilon_i.
```

Here $`g(i)`$ labels covariance groups within the integration block.
Compute $`\log E[H(X)]`$ for product or a single best event.

## Derivation

**Step 1.** On the scaled covariance, `common` is the smallest off-diagonal
entry $`a^2`$. Within-group excess covariance is $`b_g^2`$.
Check every pair, take square roots for `parent` and `extra` and
recover `sd` from $`d_i^2=C_{ii}/u_i^2-a^2-b_{g(i)}^2>0`$.
`detect_nested_plan` stores this representation. Scale cuts by
$`\mathrm{se}_i/u_i`$ too. The scale Jacobian cancels in probabilities.

**Step 2.** Given the factors, compute row means of the step weights $`h_i`$
by [`eval_active_row()`](rm__sel__eval_active_row.md) algebra. With exempt factors one, product gives

```math
E[H]=\int\varphi(z)\prod_g\left[\int\varphi(v)\prod_{i:g(i)=g}h_i(z,v)\,dv\right]dz.
```

A zero loading removes its integral. For best use the threshold
expansion of [`Event::dense()`](rm__sel__Event__dense.md) with each weight replaced inside the
product by the corresponding rank indicator.

**Step 3.** `integrate_ac` and `eval_nested_plan` replace each integral by a
standard normal Hermite sum, multiplying child sums inside the parent.
For full rules require positive common variance, `min_width`
$`=\min_i d_i/\sqrt{a^2+b_{g(i)}^2}\ge0.32`$ and at least
$`0.8\pi/\sqrt{m+0.5}`$ for $`m`$ nodes. Compare successive
values and the exterior bound to one fifth the requested relative
tolerance times the current value (above $`10^{-7}`$ for best).
With outermost node magnitude $`F`$, a union bound over axes gives

```math
2(G+1)\Phi(-F)\max(1,\max w)^k,\qquad k=1\ \text{for best},\quad k=n\ \text{for product}.
```

**Step 4.** If unresolved, condition on the parent and call
[`Event::factor_integral_ptr()`](rm__sel__Event__factor_integral_ptr.md) per child. For best, indicator weights
for one winning rank at a time give each child's rank distribution.
Combine by the minimum recursion of [`Event::conditional_ac()`](rm__sel__Event__conditional_ac.md) in logs.
A rank-one win by any row guarantees that rank, giving a lower bound
for setting the inner absolute threshold. Integrate the parent by
[`Event::normal_integral()`](rm__sel__Event__normal_integral.md) with transition widths
$`\sqrt{d_i^2+b_{g(i)}^2}/a`$ for positive `parent`.

**Step 5.** Positive `max_rules` selects proposal work only. Stop at the first
affordable resolution match or use the last affordable rule within
the cap. An unavailable or invalid estimate can give log weight zero.

## What must not change

Covariance groups need not be publications. Preserve the common factor across children and the common winning rank under best.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-grouped.R`
* `tests/testthat/test-mv-fastpaths.R`
