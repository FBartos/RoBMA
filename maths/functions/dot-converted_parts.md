<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior and posterior of converted random-effect quantities

`.projected_prior()` and `.converted_parts()` give the prior of an SD or correlation without a
coordinate of its own to [`.prior_request()`](dot-prior_request.md). `.projected_target()` and `.converted_cases()`
associate it with the posterior draws of the same quantity from [`.random_measures()`](dot-random_measures.md).

| | |
| --- | --- |
| Function | `.converted_parts()` in [R/converted-effects.R](../../R/converted-effects.R) |
| Refers to | [`.prior_request()`](dot-prior_request.md), [`.random_measures()`](dot-random_measures.md) |
| Referred to by | [`.axis_prior()`](dot-axis_prior.md), [`.random_prior()`](dot-random_prior.md) |
| Name also occurs in | `.axis_prior()`, `.axis_target()`, `.converted_cases()`, `.projected_prior()` |

## Model and estimand of projected correlation probabilities

For the fitted covariance $`T^2G`$ of the coefficients and the weights $`x,y`$ of reported ones,
the targets are $`T\sqrt{xGx^\top}`$, the correlation of $`xu`$ and $`yu`$, and the multiple correlation
of $`xu`$ with the deviations of a factor. Their laws are those under the priors of the SDs, shares
and correlations in the model.

## Derivation

1. `BayesTools::bt_random_law()` gives a closed form where the law does not depend on the SDs:
   `law` of a variable $`U`$ with the
   quantity equal to $`a+bU`$, or $`\sqrt U`$ if `root` is true.
   `.projected_probability()` passes `law`, threshold, `slope` and `shift` to
   `BayesTools::bt_law_probability()` for affine density, tails and atom.
   For a square root it passes $`t^2`$ and multiplies the density by $`2t`$.
   With $`U\sim\mathrm{Beta}(k/2,b)`$ the density of $`\sqrt U`$ at zero has the
   right limit $`2/B(1/2,b)`$ for $`k=1`$ and zero otherwise.
2. Otherwise `BayesTools::bt_derived_law()` integrates the quantity over the independent coordinates of
   `BayesTools::bt_covariance_at()`, the shares of enclosing allocations in `fractions` and the law `base` of the
   common SD. With independent SDs $`S_j`$, $`T`$ is their root mean square. If the moderators
   divide the total variance with $`T`$, neither $`T`$ nor the shares are independent of it. `.divided_unit_part()`
   then computes the quantity divided by $`T`$ and the part of the total at the same draws of all shares.
3. The values at which a state of these laws has one value are points. The rest has the density $`f/(1-p)`$, for the
   probability $`p`$ of all points.

## What must not change

Preserve atoms and exclude undefined correlations. The prior and the draws have the same units. The
density of an SD that mixes several SDs has no useful value at zero, so that a test against zero is refused.

## Decisions

* `2026-10-30-centered-factors-are-exchangeable-units`
* `2027-01-01-two-modes-of-factor-summaries`
* `2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

* `tests/testthat/test-coefficient-coding.R`
* `tests/testthat/test-converted-effects.R`
* `tests/testthat/test-maths-likelihood.R`
* `maths/checks/shared-factor.wl`
* `maths/checks/projected-correlation.wl`
