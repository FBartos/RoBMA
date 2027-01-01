<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of a correlation with a centered factor

`.projected_prior()` maps this law for display. `.projected_target()` associates
it with the posterior draws of the same quantity from [`.random_measures()`](dot-random_measures.md).

| | |
| --- | --- |
| Function | `.projected_law()` in [R/coefficient-coding.R](../../R/coefficient-coding.R) |
| Refers to | [`.random_measures()`](dot-random_measures.md) |
| Referred to by | [`.block_correlation()`](dot-block_correlation.md) |
| Name also occurs in | `.projected_prior()`, `.projected_target()` |

## Model and estimand of projected correlation probabilities

The targets are the correlation of a random coefficient with the deviation of
one factor level, and its multiple correlation $`T`$ with all deviations.

## Derivation

1. `BayesTools::bt_random_law()` returns `law` of a variable $`U`$ with the
   quantity equal to $`a+bU`$, or $`T=\sqrt U`$ if `root` is true.
2. `.projected_probability()` passes `law`, threshold, `slope` and `shift` to
   `BayesTools::bt_law_probability()` for affine density, tails and atom.
   For a square root it passes $`t^2`$ and multiplies the density by $`2t`$.
   With $`U\sim\mathrm{Beta}(k/2,b)`$ the density of $`T`$ at zero has the
   right limit $`2/B(1/2,b)`$ for $`k=1`$ and zero otherwise. Negative
   thresholds lie below the support of $`T`$.

## What must not change

Preserve atoms and exclude undefined correlations. A quantity that mixes
coefficients with different SDs in original units has no prior of its own.

## Decisions

* `2026-10-30-centered-factors-are-exchangeable-units`
* `2027-01-01-two-modes-of-factor-summaries`

## Checks

* `tests/testthat/test-coefficient-coding.R`
* `tests/testthat/test-maths-likelihood.R`
* `maths/checks/shared-factor.wl`
* `maths/checks/projected-correlation.wl`
