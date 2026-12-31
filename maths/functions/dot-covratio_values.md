<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Change in posterior covariance determinant

`covratio.brma()` and [`influence.brma()`](influence.brma.md) compare unexpanded coordinates.

| | |
| --- | --- |
| Function | `.covratio_values()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`influence.brma()`](influence.brma.md) |
| Referred to by | [`.coefficient_block()`](dot-coefficient_block.md), [`influence.brma()`](influence.brma.md) |
| Name also occurs in | `covratio.brma()`, `influence.brma()` |

## Model and estimand of COVRATIO

For the varying columns of `X` let $`V(p)`$ be the posterior covariance
under draw probabilities $`p`$. For each deletion column $`w_i`$ of `w`
return $`|V(w_i)|/|V(1/S)|`$ for $`S`$ draws.

## Derivation

1. Remove constant columns. Center and rescale each remaining column
   once. The common squared determinant of that transformation cancels.
2. Center again at the weighted mean and multiply rows by $`\sqrt{p_s}`$.
   With QR factorization $`QR`$ the covariance is $`R^\top R`$, so `volume`
   is $`2\sum_j\log|R_{jj}|`$.
3. Exponentiate the deleted log volume minus `reference`.

## What must not change

Empty or singular covariances yield undefined ratios. Do not expand
a factor into linearly dependent columns.

## Decisions

None recorded

## Checks

* `tests/testthat/test-influence.R`
* `tests/testthat/test-maths-likelihood.R`
