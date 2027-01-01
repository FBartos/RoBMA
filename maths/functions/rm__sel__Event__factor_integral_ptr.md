<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One-factor publication normalizer

Used by `Event::normalizer_r1()`, the general dispatcher and child integrals in [`Event::nested()`](rm__sel__Event__nested.md).

| | |
| --- | --- |
| Function | `rm::sel::Event::factor_integral_ptr()` in [src/selection_integrals.cpp](../../src/selection_integrals.cpp) |
| Refers to | [`rm::sel::Event::conditional_ac()`](rm__sel__Event__conditional_ac.md), [`rm::sel::Event::nested()`](rm__sel__Event__nested.md), [`rm::sel::Event::normal_integral()`](rm__sel__Event__normal_integral.md), [`rm::sel::eval_active_row()`](rm__sel__eval_active_row.md) |
| Referred to by | [`rm::sel::Event::conditional_ac()`](rm__sel__Event__conditional_ac.md), [`rm::sel::Event::full_factor()`](rm__sel__Event__full_factor.md), [`rm::sel::Event::nested()`](rm__sel__Event__nested.md), [`rm::sel::Event::normal_integral()`](rm__sel__Event__normal_integral.md), [`rm::sel::Event::normalizer_cov()`](rm__sel__Event__normalizer_cov.md), [`rm::sel::Event::proposal()`](rm__sel__Event__proposal.md) |
| Name also occurs in | `src/selection_event.h`, `src/selection_integrals.cpp` |

## Model and estimand of the one-factor integral

For $`X_i=s\mu_i+l_i Z+d_i\epsilon_i`$ in the direction of selection,
all latent variables independent standard normals, write
$`h(z)=E[H(X)\mid Z=z]`$ as in [`Event::conditional_ac()`](rm__sel__Event__conditional_ac.md). Compute

```math
\log Z_H=\log\int\varphi(z)h(z)\,dz.
```

## Derivation

**Step 1.** Zero `load` leaves $`h(0)`$. A constant product weight gives
$`w^{|E|}`$ on eligible rows. Otherwise each cut $`c`$ has a
transition where the mean crosses the threshold, with center and width

```math
z_*=(c\,\mathrm{se}_i-s\mu_i)/l_i,\qquad a_i=d_i/|l_i|.
```

For $`a_i\le0.6`$, `transition` places `knots` at the center
and three and eight widths on either side.

**Step 2.** With no knots, positive weights, at most 32 rows and no absolute
threshold, try standard normal Hermite rules

```math
Z_H\approx\sum_k p_k h(z_k),\qquad \sum_k p_k=1.
```

`FactorPrecomp::build` stores `slope` $`=l_i/d_i`$ and standardized
cuts at zero. `eval_rule` shifts each cut by minus `slope` times the
node (reversed for a single cut), multiplies [`eval_active_row()`](rm__sel__eval_active_row.md)
equivalents and retries via log sums when needed.

**Step 3.** For $`b=1`$ under best and $`b=|E|`$ under product,
$`\min(w)^b\le Z_H\le\max(w)^b`$. From 25 nodes on, check both
successive log values and the exterior contribution bounded by
$`2\max(w)^b\Phi(-|z_1|)`$ against the estimate.
The tolerance is $`\min(10^{-9},0.01\,\mathrm{relTol})`$.
Otherwise use [`Event::normal_integral()`](rm__sel__Event__normal_integral.md) with the knots and log bounds.

## What must not change

Average the conditional weight before taking its log. Zero residual variance can create a true jump.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-selection.R`
* `tests/testthat/test-mv-fastpaths.R`
* `tests/testthat/test-selection-grouped.R`
