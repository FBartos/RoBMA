<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior values and conditioning events

Builds the coordinates used by [`summary.brma()`](summary.brma.md), [`coef.brma()`](coef.brma.md) and draw exports.

| | |
| --- | --- |
| Function | `.summary_blocks()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.random_measures()`](dot-random_measures.md), [`.reported_terms()`](dot-reported_terms.md), [`.scale_coordinates()`](dot-scale_coordinates.md), [`coef.brma()`](coef.brma.md), [`summary.brma()`](summary.brma.md) |
| Referred to by | [`.estimate_bt_table()`](dot-estimate_bt_table.md), [`coef.brma()`](coef.brma.md), [`summary.brma()`](summary.brma.md) |
| Name also occurs in | `.random_draw_events()`, `coef.brma()`, `interpret.brma()`, `summary.brma()` |

## Model and estimand of reported parameters

A reported coordinate $`h(\theta,M)`$ has the posterior law over
all defined rows, or the law conditional on its inclusion event $`A`$.
Location coefficients are contrasts in the requested design basis,
scale terms are SD intercepts or log-SD contrasts, and random terms
are the coordinates of [`.random_measures()`](dot-random_measures.md).

## Derivation

1. Resolve location contrasts in the reporting basis with [`.reported_terms()`](dot-reported_terms.md),
   as effects of levels or design columns. All levels of
   a factor use its term gate. If recentering induces an intercept,
   pass its basis row and fit to `BayesTools::bt_project()` for the
   event, and the model and draws to `BayesTools::bt_basis_inputs()`
   for the transformed coefficient.
2. Use [`.scale_coordinates()`](dot-scale_coordinates.md) for the scale regression. For a cluster
   split use inclusion of the allocation and positive total SD. Pair
   block SDs and multipliers with block inclusion. For shares use the
   relevant split and `.share_active()` or the positive root where
   appropriate. Correlations require defined variances. Keep local
   and global denominators separate.
3. For PET, PEESE or selection weights use the event that the sampled
   branch has that mechanism. A single two-sided law of a fit without
   model averaging reports each symmetric interval once. Model-averaged
   fits use the common one-sided grid, even with one weight function.

## What must not change

Evaluate transformations before subsetting. Keep an undefined ratio
distinct from a defined point mass. Compact tables retain the same events.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
* `tests/testthat/test-draws.R`
* `tests/testthat/test-round2-architecture.R`
