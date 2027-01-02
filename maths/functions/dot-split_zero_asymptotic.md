<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Leading power and coefficient of a share near zero

| | |
| --- | --- |
| Function | `.split_zero_asymptotic()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | none |
| Referred to by | [`.select_varying_split()`](dot-select_varying_split.md) |
| Name also occurs in | `.multi_split_zero_density()`, `.select_varying_split()`, `.split_zero_density()` |

## Model and estimand of a leading share

For a share $`U`$, or $`1-U`$ if reversed, with $`f(u)\sim Cu^{a-1}`$ as
$`u\downarrow0`$, return $`a`$ and $`C`$.

## Derivation

**Step 1.** `BayesTools::bt_zero_order()` gives $`a`$ for a share that is not reversed. For
reversed shares expand $`f(1-u)`$ at zero, using the second Beta shape, a
moment zero at one, or the faster decay of an inverse-moment prior located at one.

**Step 2.** With original Beta shapes $`a,b`$, or forward Gamma shape and rate $`a,r`$,
the respective leading constants recovered at interior `x0` are

```math
C_{\rm B}=\frac{f(x_0)}{x_0^{a-1}(1-x_0)^{b-1}},\qquad C_{\rm G}=\frac{f(x_0)e^{rx_0}}{x_0^{a-1}}.
```

These retain the truncation constant. For a forward beta-prime
share of scale $`s`$, divide the truncated density by
$`x_0^{a-1}(1+x_0/s)^{-a-b}`$ to obtain $`C`$.

**Step 3.** The fallback returns zero for the other orders above one.

## What must not change

Order and leading coefficient are distinct. A zero placeholder for
the coefficient cannot establish a zero limit when the transformed
order is one.

## Decisions

None recorded

## Checks

`tests/testthat/test-astra-final-fixes.R` and `tests/testthat/test-maths-scalar-tests.R`.
