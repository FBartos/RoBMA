<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Region tests with general allocation fractions

Integrates non-beta or truncated paths for [`.scalar_probability()`](dot-scalar_probability.md).

| | |
| --- | --- |
| Function | `.deep_probability()` in [R/hypothesis-allocation.R](../../R/hypothesis-allocation.R) |
| Refers to | [`.beta_product_probability()`](dot-beta_product_probability.md), [`.scalar_probability()`](dot-scalar_probability.md) |
| Referred to by | [`.scalar_probability()`](dot-scalar_probability.md) |
| Name also occurs in | `.scalar_probability()` |

## Model and estimand of a region under nested allocation

For independent continuous split laws and independent root $`T`$,
the event is $`T\sqrt{\prod_i U_i}<x`$ or its strict reverse.

## Derivation

1. Delegate full beta products to [`.beta_product_probability()`](dot-beta_product_probability.md). Otherwise
   construct independent quadrature nodes using `BayesTools::bt_quantile()`
   on each split at $`p=u^2(3-2u)`$, with weight factor $`6u(1-u)`$.
   A reversed split uses $`1-Q(1-p)`$. Multiply node values and masses
   separately to form `product` and `weight`.
2. For a fixed root integrate all but the last fraction. If their product
   is $`v`$, use `BayesTools::bt_cdf()` for the final law at
   $`x^2/(T^2v)`$, complementing both argument and CDF for a reversed split.
3. Otherwise integrate all splits. At $`x/\sqrt v`$ use
   `BayesTools::bt_law_probability()` with the root law and affine map.
   For two fractions the density also takes the factor $`1/\sqrt v`$.
   Compare successive orders for each returned quantity.

## What must not change

Limit this fallback to four numerical dimensions. An unavailable density is not zero evidence.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis-allocations.R`
* `tests/testthat/test-milestone6-allocations.R`
