<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior probability coordinate of a variance share

Uses the share of the requested child for integration and inversion.

| | |
| --- | --- |
| Function | `.split_oriented_law()` in [R/density-scalar.R](../../R/density-scalar.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.split_cdf()`, `.split_quantile()` |

## Model and estimand of an oriented share

For continuous prior fraction $`R`$ on $`[l,h]`$ with CDF
$`F`$, use $`U=R`$ or, for `reverse`, $`U=1-R`$.
The integration coordinate is $`q=F_U(U)`$, uniform on $`[0,1]`$.

## Derivation

1. Reversal maps support to $`[1-h,1-l]`$ with absolute derivative
   one. Substitution in $`r^{a-1}(1-r)^{b-1}`$ interchanges the Beta
   shapes. Rebuild that law with the reversed truncation limits.
2. Otherwise `.split_cdf()` and `.split_quantile()` use
   $`F_U(u)=1-F(1-u)`$ and $`F_U^{-1}(q)=1-F^{-1}(1-q)`$
   for reversed shares. Pass the corresponding bounded arguments to
   `BayesTools::bt_cdf()` and `BayesTools::bt_quantile()`. Forward
   shares use those functions directly.

## What must not change

Use the same orientation for the draw, inverse and support.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-scalar-tests.R`.
