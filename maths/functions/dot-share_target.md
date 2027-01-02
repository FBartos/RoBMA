<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Target of a share of an ordered factor

Resolves `o[share: b]` for tests, plots and priors.

| | |
| --- | --- |
| Function | `.share_target()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.reported_terms()`](dot-reported_terms.md), [`.scalar_target()`](dot-scalar_target.md) |
| Referred to by | none |
| Name also occurs in | `.density_values()`, `.diagnostic_values()`, `.prior_request()`, `.scalar_quantity()` |

## Model and estimand of a share of an ordered factor

The differences between adjacent levels are $`T s_k`$ for the total $`T`$ and
$`s\sim\mathrm{Dirichlet}(\alpha)`$. The target is the fraction $`s_k`$.

## Derivation

1. The marginal prior of $`s_k`$ is $`\mathrm{Beta}(\alpha_k,\sum_{j\ne k}\alpha_j)`$, with and without the term in the model.
2. Draws without the term are those of this prior, as in [`.reported_terms()`](dot-reported_terms.md). A conditional
   test keeps the draws with the term.
3. In a scale formula the share has a value in the draws with heterogeneity only.
4. The likelihood depends on $`s`$ through the differences $`Ts_k`$, so that a move of one share alone is no move of a
   coordinate of the model. The posterior density at a point is the kernel estimate (`density_method = "KDE"`).
5. Shares of different factors or formulas have names of their own in `weights`, which `.affine_sum()` does not add up.

## What must not change

Tests and plots use the draws that `as_draws()` returns.

## Decisions

`2027-01-01-two-modes-of-factor-summaries`

## Checks

`tests/testthat/test-coefficient-names.R`
