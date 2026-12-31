<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inverse moment of a positive root

| | |
| --- | --- |
| Function | `.law_inv_moment()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | none |
| Referred to by | [`.multi_split_zero_density()`](dot-multi_split_zero_density.md), [`.split_zero_density()`](dot-split_zero_density.md) |
| Name also occurs in | `.multi_split_zero_density()`, `.split_zero_density()` |

## Model and estimand of an inverse root moment

For $`R`$ with declared density $`f`$ on $`[l,h]`$ and
positive $`T=b+kR`$, the requested finite moment is

```math
\mathrm E[T^{-p}]=\int_l^h f(r)(b+kr)^{-p}\,dr.
```

## Derivation

Use `BayesTools::bt_log_density()` at `r` minus `power` times
$`\log T`$ in the exponent. For infinite upper support put
$`r=l+s u/(1-u)`$ with `unit` $`s`$ the positive finite median
from `BayesTools::bt_quantile()` or one. Then
$`dr=s\,du/(1-u)^2`$ on the unit interval.

## What must not change

Apply the inverse power to the full affine root, including its offset.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-scalar-tests.R`.
