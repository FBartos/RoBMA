<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Quantity named by a hypothesis

Resolves one operand before arithmetic or selection of the test event.

| | |
| --- | --- |
| Function | `.declared_operand()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.grid()`](dot-grid.md), [`.scalar_target()`](dot-scalar_target.md), [`.term_matrix()`](dot-term_matrix.md) |
| Referred to by | none |
| Name also occurs in | `.operand()` |

## Model and estimand of a hypothesis operand

A named coefficient or level is a scalar $`w^\top\beta`$ in the
requested predictor units. The name `mu` (or `effect`) is the location intercept
of the fitted design, and `intercept` is the one in the requested units. A marginal level is the entire fitted
location $`W(u)\gamma`$ from [`.grid()`](dot-grid.md). A derived scalar has the
law specified by [`.scalar_target()`](dot-scalar_target.md) on the states where it is defined.
Standalone draws represent one scalar with the supplied prior.

## Derivation

1. For a fitted term, `.target()` supplies the coefficient map from
   [`.term_matrix()`](dot-term_matrix.md). For a named cell or printed row, extract its row
   with `.contrast_row()`. For the name of a design column, `.column_target()` takes the
   row of the map of `.reporting()` before cell expansion.
   For a marginal object take the selected grid row instead.
2. For a derived quantity retain its branch declarations. These cover
   SDs, variances, log SDs, allocations, multipliers, correlations and
   bias slopes. For example, an SD times the square root of a variance
   share gives a component SD. Squaring gives its variance. An absent
   PET or PEESE slope contributes zero to an averaged test.
3. `.scalar_hypothesis()` supplies one sample with prior weight one
   and offset zero. For mixed discrete and continuous priors only the
   prior calculation separates components, so the posterior density
   estimate incorrectly includes spike draws.

## What must not change

Use the declared component and basis. `mu` and the names of an SD do not depend
on `standardized`, so that they equal `summary_heterogeneity()`. Only the SDs of the
coefficients next to random slopes follow it. Keep selection weights and the
bias model indicator out of scalar tests.

## Decisions

* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

`tests/testthat/test-restored-behaviour.R` and `tests/testthat/test-hypothesis-allocations.R`
