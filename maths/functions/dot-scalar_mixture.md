<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar prior alternatives

| | |
| --- | --- |
| Function | `.scalar_mixture()` in [R/request.R](../../R/request.R) |
| Refers to | [`.nonnegative_law()`](dot-nonnegative_law.md) |
| Referred to by | [`.attach_variance()`](dot-attach_variance.md), [`.resolve()`](dot-resolve.md) |
| Name also occurs in | `.attach_variance()`, `.resolve()` |

## Model and estimand of the prior mixture

For positive weights $`a_j`$ and component laws $`F_j`$, use
$`P(X\in A)=\sum_j a_j F_j(A)/\sum_j a_j`$ on the fitted scale.

## Derivation

1. For `tau` apply [`.nonnegative_law()`](dot-nonnegative_law.md) first. `.rescale_law()`
   delegates to `BayesTools::bt_rescale()`. A multiplier $`c`$
   scales normal SDs and Student scales at fixed location, multiplies
   uniform endpoints, divides gamma and exponential rates and adds
   $`\log c`$ to lognormal `meanlog`. Point values stay fixed.
2. Keep a single law directly. Otherwise pass the component list
   with its relative weights to `BayesTools::bt_mixture()`.

## Decisions

None recorded

## Checks

`tests/testthat/test-mixture-membership.R`.
