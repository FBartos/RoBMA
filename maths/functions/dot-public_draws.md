<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reported joint posterior coordinates

Aligns posterior exports with summary coefficients, random quantities and events.

| | |
| --- | --- |
| Function | `.public_draws()` in [R/predict.R](../../R/predict.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.fit_array()` |

## Model and estimand of reported posterior draws

For joint draw $`\theta_d`$ report $`h_j(\theta_d)`$ in coordinate $`j`$
on its defining population $`A_j`$. Conditional exports mark the
complement of each $`A_j`$ missing while preserving the joint row index.

## Derivation

1. For raw locations use `BayesTools::bt_basis_inputs()` with the model
   and draws. Keep any induced intercept and sum transformed increments
   to recover ordered totals. For log scales apply `BayesTools::bt_basis()`
   to the design and multiply its matrix by $`(0,\alpha)^T`$.
   Add the first element to $`\log t`$ for the log intercept. An SD is
   $`t`$, at the origin of the fitted design.
2. Resolve inclusion by model group, bias branch or the random coordinate's
   summary event. Variances inherit SD events and multipliers their block
   event. Append reported random measures on those same rows.
3. `given` masks excluded entries. Undefined correlations and log zero
   are missing. Preserve structural zeros on the SD scale.

## What must not change

Do not independently compact columns. Leave model states and auxiliary
draws aligned. Basis fallback must remain visible.

## Decisions

`2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-draws.R`
* `tests/testthat/test-summary.R`
