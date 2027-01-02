<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coefficients in original units

Records the conversion of a location or scale formula for all outputs.

| | |
| --- | --- |
| Function | `.original_record()` in [R/formula-parsing.R](../../R/formula-parsing.R) |
| Refers to | none |
| Referred to by | [`.scale_target()`](dot-scale_target.md) |
| Name also occurs in | `.explicit_scale_plan()`, `.random_design()`, `.resolve()`, `.scale_plan()` |

## Model and estimand of coefficients in original units

For fitted columns $`X`$ and coefficients $`\beta`$ report $`B\beta`$
with $`X_0B=X`$ for the columns $`X_0`$ of the predictors in their own units.

## Derivation

1. `BayesTools::bt_original_design()` returns the design of $`X_0`$ and $`B`$. Its
   formula has the lower-order terms of all products of centered predictors, also
   those that the formula leaves out. They follow from the fitted coefficients.
2. `added` are the terms with such rows. They have no prior inclusion of their own:
   `.contributor_event()` and the projections with an event of `NULL` use the union of the
   terms with a nonzero weight.

## What must not change

The fitted model has no added coefficients. A note names the added terms.

## Decisions

`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-formula-parsing.R`
