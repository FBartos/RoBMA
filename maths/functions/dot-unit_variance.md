<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mean marginal variance of the random effects for a unit SD

| | |
| --- | --- |
| Function | `.unit_variance()` in [R/request.R](../../R/request.R) |
| Refers to | none |
| Referred to by | [`.total_division()`](dot-total_division.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the unit variance

For estimate $`i`$ the random effects have the marginal variance
$`\tau^2r_i^2\sum_ks_kK_{k,ii}`$, with the relative SD $`r_i=\exp(z_i^\top\gamma)`$ of a
scale regression, the variance $`s_k`$ of block $`k`$ relative to $`\tau^2`$ and its
matrix $`K_k`$, which contains the rows of its design. Return

```math
c(\psi)=\frac1n\sum_{i=1}^nr_i^2\sum_ks_kK_{k,ii}.
```

## Derivation

1. `expr` states $`s_k`$ in terms of the fitted shares. Replace every gate by one, so
   that all random effects count as included.
2. The diagonal of $`K_k`$ is that of $`ZGZ^\top`$, with the full covariance matrix
   of the effects of a block.
3. Without a scale regression $`c=\sum_ks_k\bar K_k`$ with the mean diagonal
   $`\bar K_k`$. If every diagonal, multiplier and row length is one, the shares
   add up to one and $`c=1`$ (`.unit_loadings()`).
4. `.log_unit_variance()` evaluates $`\log c`$ for draws, taking out the largest
   $`r_i^2`$ first.

## What must not change

The prior of the total must not depend on the gates of random effects.
The code of the sampler and `log_value` state the same function.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-heterogeneity.R`
