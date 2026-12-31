<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Declared marginal and individual models

Tabulates marginal or joint model probabilities and evidence.

| | |
| --- | --- |
| Function | `summary_models.RoBMA()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.inclusion_row()`](dot-inclusion_row.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of model probabilities

For independent declared axes with masses $`\pi_{jk}`$ the individual
model $`m`$ has prior probability $`\prod_j\pi_{j,m_j}`$. A joint prior of gates
gives the probability of their configuration in place of the product.
Its posterior mass is the joint probability of the same state tuple.

## Derivation

1. Keep varying visible axes from `.model_axes()`. For marginal tables
   use one indicator $`1\{M_j=k\}`$ per state.
2. For individual models form the Cartesian `grid` and multiply
   declared prior masses. Match occupied tuples from `.model_groups()`.
   Pass `membership` equality and each prior mass to [`.inclusion_row()`](dot-inclusion_row.md).
   With no varying axes the only joint model has mass one.
   `BayesTools::bt_gate_mass()` gives the mass of the gates of a joint prior. Omit
   impossible configurations, and split an open axis by the masses of its components.

## What must not change

Include unvisited declared models. Posterior axes can be dependent.
Compare each model with its entire complement.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
