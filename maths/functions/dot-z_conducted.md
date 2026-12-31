<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Studies conducted behind the published ones

Extrapolation of [`.z_slices()`](dot-z_slices.md) and [`as_zplot.brma()`](as_zplot.brma.md) for models with a general selection plan.

| | |
| --- | --- |
| Function | `.z_conducted()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | [`.z_slices()`](dot-z_slices.md), [`as_zplot.brma()`](as_zplot.brma.md) |
| Referred to by | [`.z_slices()`](dot-z_slices.md), [`as_zplot.brma()`](as_zplot.brma.md) |
| Name also occurs in | `.z_slices()`, `as_zplot.brma()` |

## Model and estimand of the conducted studies

Before publication $`Y=C+U`$ with retained variation $`C\sim N(m,H)`$, which includes the sampling errors if
selection conditions on them, and integrated variation $`U\sim N(0,I)`$. The estimates of a publication unit $`g`$
are published together with probability $`A_g(c)=E[W_g(Y)|C=c]`$ relative to the reference weight one. A published
unit with context $`c`$ represents $`1/A_g(c)`$ conducted ones. The intensity of z scores of the conducted studies is

```math
r_i(z)=E_C\left[\frac{f_{Z_i|C}(z)}{A_{g(i)}(C)}\right].
```

It gives the mean mass $`w=k^{-1}\sum_i\int r_i`$ and the discovery rate $`\sum_i\int_{|z|>t}r_i/\sum_i\int r_i`$.

## Derivation

1. Under product selection, estimates that share integrated variation form a unit. Under the rule "best" the unit is the
   publication group. A unit follows from the model and not from the values of a draw, so that a heterogeneity of zero
   does not split a study. The published law is normalized given $`C`$, so that $`C`$ keeps its
   distribution $`N(m,H)`$ among the published units.
2. `.selection_eval_block()` gives $`\log A_g`$. Without retained variation there is a single context $`C=m`$.
   Otherwise average over independent contexts from `.block_innovation()` and `.gaussian_rows()`. Their number
   decreases with the number of posterior draws, because the errors average out over the draws.
3. Exempt estimates are always published and have $`A=1`$.
4. With integrated sampling errors $`I_{ii}\ge s_i^2`$, and the average of the normal densities is smooth in $`z`$.
   With retained errors use $`r_i(z)=f_{Z_i}(z)E[1/A(C)|Z_i=z]`$ and estimate the expectation by the average of
   $`1/A`$ with weights proportional to $`f_{Z_i|C}(z)`$, where the SD of this kernel is at least .1.
   An integrated variance of zero makes $`A`$ a step function. The variance of
   $`10^{-8}s_i^2`$ gives the same steps.

## What must not change

Do not count a unit more often than its estimates are published together.

## Decisions

`2026-12-31-zplot-describes-conducted-studies`

## Checks

* `tests/testthat/test-zplot-conducted.R`
