<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint posterior model membership

Identifies models for probability tables, model plots and plug-in funnels.

| | |
| --- | --- |
| Function | `.model_states()` in [R/summary.R](../../R/summary.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.checked_traces()`, `.indicator_movement()`, `.indicator_traces()`, `.model_groups()`, `.model_panel()`, `.public_draws()`, `summary_models.RoBMA()` |

## Model and estimand of model states

For each posterior row the state is a tuple of gate outcomes,
eligible scalar mixture components and the single sampled bias branch.
A marginal model event fixes one entry. A joint event fixes the tuple
on the requested axes.

## Derivation

1. Encode ordinary term states as one plus the inclusion indicator.
   Factor coordinates share their term's event. For a scalar mixture
   with $`k_0`$ null components encode off choice $`l`$ by $`l`$ and
   on choice $`j`$ by $`k_0+j`$. Use `bias_indicator` directly.
2. `.model_axes()` assigns the declared masses, including mixture
   probabilities times their branch masses. `.model_groups()`
   partitions the rows with equal state tuples. A group's empirical
   probability is its count divided by the total draw count.

## What must not change

Distinct bias branches can share a hypothesis. Never infer branch
identity from numerical equality of sampled parameters.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
* `tests/testthat/test-draws.R`
