<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coordinates of posterior influence diagnostics

Prepares the columns for `.dfbetas_table()` and [`.covratio_values()`](dot-covratio_values.md).

| | |
| --- | --- |
| Function | `.coefficient_block()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`.covratio_values()`](dot-covratio_values.md) |
| Referred to by | none |
| Name also occurs in | `covratio.brma()`, `dfbetas.brma()`, `influence.brma()`, `vif.brma()` |

## Model and estimand of the coefficient population

For posterior parameter $`\theta`$ each column is a requested quantity
$`g_j(\theta)`$ on the chosen design scale. Full and deleted summaries
use the same function and the same draw support.

## Derivation

1. For location coefficients take fitted inputs or ask
   `BayesTools::bt_basis_inputs()` for original coordinates using
   the fitted model and draws. Display blocks handle level contrasts
   and bias parameters.
2. For an SD root $`t`$ and log slopes $`\gamma`$, `BayesTools::bt_basis()`
   supplies the design's coefficient map $`B`$. In the unexpanded original
   basis set $`a=B(0,\gamma^\top)^\top`$ and return
   $`(t\exp a_1,a_2,\ldots)`$. Zero SD remains zero.
   For explicit plans, the unexpanded scale block keeps only the
   first SD per multi-SD root and the empty expanded block causes
   default scale DFBETAS to fail.
3. For random effects take `.random_quantities()` in the requested basis.
   Require a defined column for every draw. Unrequested incomplete shares
   can be omitted from the collection with a note.

## What must not change

Transform before averaging. A missing variance share does not represent zero.

## Decisions

None recorded

## Checks

* `tests/testthat/test-influence.R`
