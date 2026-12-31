<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Order of prior mass near zero

| | |
| --- | --- |
| Function | `.zero_order()` in [R/request.R](../../R/request.R) |
| Refers to | [`.law_zero_order()`](dot-law_zero_order.md), [`.resolve()`](dot-resolve.md) |
| Referred to by | [`.improper_redundancy()`](dot-improper_redundancy.md) |
| Name also occurs in | `.improper_redundancy()` |

## Model and estimand of the SD prior order

For a continuous SD with polynomial mass $`P(t<\epsilon)\asymp \epsilon^a`$, use exponent $`a`$. With singular sampling covariance
and full joint support, a sampling-null direction has generalized
eigenvalue one for the Jeffreys trace, leaving order $`dt/t`$.

## Derivation

Take the minimum [`.law_zero_order()`](dot-law_zero_order.md) over mixture components, zero
for the improper kernel and infinity for absent or unassessed
structured laws. Infinity is a screen flag. [`.resolve()`](dot-resolve.md) excludes
a common SD atom at zero for singular sampling covariance before
this calculation, which would assign that atom order one.

## Decisions

None recorded

## Checks

`tests/testthat/test-redundant-estimates.R`.
