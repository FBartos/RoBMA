<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Power of a prior density near zero

Classifies the behavior of a root or a share before taking products.

| | |
| --- | --- |
| Function | `.law_zero_order()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | none |
| Referred to by | [`.law_variance_zero_density()`](dot-law_variance_zero_density.md), [`.select_varying_split()`](dot-select_varying_split.md), [`.split_zero_density()`](dot-split_zero_density.md), [`.zero_order()`](dot-zero_order.md) |
| Name also occurs in | `.law_variance_zero_density()`, `.multi_split_zero_density()`, `.select_varying_split()`, `.split_zero_asymptotic()`, `.split_zero_density()`, `.zero_order()` |

## Model and estimand of prior order at zero

Write $`f(x)\sim Cx^{a-1}`$ as $`x\downarrow0`$, with
$`0<C<\infty`$. Return $`a`$, using infinity for support away
from zero or decay faster than any power. `.split_zero_asymptotic()`
also supplies the coefficient needed for a leading share.

## Derivation

**Step 1.** Positive finite density gives order one. Gamma shape and the
first Beta or beta-prime shape give $`a`$ by factoring out
$`x^{a-1}`$. A moment prior centered at zero contributes
$`x^{2k}`$, hence order $`2k+1`$. Lognormal and inverse
exponential tails vanish faster than powers. The fallback uses
the finite log density test from `BayesTools::bt_log_density()`.
An inverse-moment prior vanishes at its location. The code gives
every inverse-moment prior with lower bound zero infinite order,
which is right for location zero only. With another location the
density at zero is positive and the order is one, so the returned
ordinate of a split SD or a variance at zero can be wrong.

**Step 2.** For reversed shares expand $`f(1-u)`$ at zero, using the
second Beta shape or a moment zero at one. With original Beta
shapes $`a,b`$, or forward Gamma shape and rate $`a,r`$,
the respective leading constants recovered at interior `x0` are

```math
C_{\rm B}=\frac{f(x_0)}{x_0^{a-1}(1-x_0)^{b-1}},\qquad C_{\rm G}=\frac{f(x_0)e^{rx_0}}{x_0^{a-1}}.
```

These retain the truncation constant. For a forward beta-prime
share of scale $`s`$, divide the truncated density by
$`x_0^{a-1}(1+x_0/s)^{-a-b}`$ to obtain $`C`$.
The fallback instead returns zero for orders other than one,
losing the finite SD density at $`a=1/2`$.

## What must not change

Order and leading coefficient are distinct. A zero placeholder for
the coefficient cannot establish a zero limit when the transformed
order is one.

## Decisions

None recorded

## Checks

`tests/testthat/test-astra-final-fixes.R` and `tests/testthat/test-maths-scalar-tests.R`.
