<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Contrasts of the factors of a formula

`.fixed_design()` passes them to `BayesTools::bt_design()`.

| | |
| --- | --- |
| Function | `.factor_contrasts()` in [R/formula-parsing.R](../../R/formula-parsing.R) |
| Refers to | [`.group_priors()`](dot-group_priors.md) |
| Referred to by | none |
| Name also occurs in | `.fixed_design()`, `.random_design()` |

## Model and estimand of the contrast of a factor

The contrast matrix fixes the design columns $`X_t`$ for term $`t`$.
Its coefficient prior induces a law on the contribution $`X_t\beta_t`$.
All terms and both hypotheses have the same contrast of a factor.

## Derivation

1. Collect the prior of each main effect under both hypotheses. It can be a prior
   of all terms or that of a shrinkage group (`.formula_term_prior()`).
2. `BayesTools::bt_factor_contrasts()` takes the contrast of these priors, or else
   `set_contrast_factor_predictors`.
3. `.check_group_contrasts()` compares the contrast of a shrinkage group with those of its
   terms. `BayesTools::bt_expand_priors()` checks the other priors in [`.group_priors()`](dot-group_priors.md).

## What must not change

The prior of an interaction sets no contrast, also where a factor has no main effect.

## Decisions

`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-formula-parsing.R` and `tests/testthat/test-joint-priors.R`
