<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Cook's distance for fixed locations

Used by `cooks.distance.brma()` and [`influence.brma()`](influence.brma.md).

| | |
| --- | --- |
| Function | `.cook_value()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`.deletion_moments()`](dot-deletion_moments.md), [`influence.brma()`](influence.brma.md) |
| Referred to by | [`.deletion_moments()`](dot-deletion_moments.md), [`influence.brma()`](influence.brma.md) |
| Name also occurs in | `cooks.distance.brma()`, `influence.brma()` |

## Model and estimand of Cook's distance

For fixed location draws $`\mu`$, full posterior covariance $`V_\mu`$
and $`\Delta_i=E\mu-E_{-i}\mu`$, report
$`D_i=\Delta_i^\top V_\mu^+\Delta_i`$, using the inverse on the supported span.

## Derivation

1. [`.deletion_moments()`](dot-deletion_moments.md) applies the same invertible diagonal change
   to draws and shifts. For $`V=LL^\top`$ with full column rank and
   $`\Delta=Lh`$, the quadratic equals $`h^\top h`$ in either basis.
2. Form `spread` with sample denominator $`S-1`$ for $`S`$ draws.
   In its eigenbasis `shift` gives coordinates $`u_j`$. Sum
   $`\sum_j u_j^2/\lambda_j`$ over eigenvalues exceeding
   $`\lambda_{\max}\sqrt{\epsilon}`$ in the scaled basis.

## What must not change

Keep the full posterior covariance and do not divide by design rank.
An empty span gives zero.

## Decisions

`2026-10-26-cooks-distance-is-not-divided-by-rank`

## Checks

* `tests/testthat/test-influence.R`
* `tests/testthat/test-maths-likelihood.R`
