<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Support checks for candidate hypotheses

Screens declared priors for the catalogue from `hypothesis_quantities.brma()`.

| | |
| --- | --- |
| Function | `.several_values()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.point_evidence()`](dot-point_evidence.md) |
| Referred to by | none |
| Name also occurs in | `hypothesis_quantities.brma()` |

## Model and estimand of a discrete candidate

A distribution on a finite set $`S`$ with $`|S|>1`$ can assign
positive mass to both sides of a cut but has no continuous density.
The catalogue reports candidate tests, before a threshold is supplied.

## Derivation

1. For each contributing ID, collect the alternative and, where
   averaged, null laws. Expand mixture components. If all are point
   laws, count distinct support values. Return true when every count
   is known and at least one exceeds one.
2. The catalogue separately probes each static contrast with
   `BayesTools::bt_linear_probability()` at zero and
   `BayesTools::bt_continuous_support()` with `conditional = TRUE`.
   A row with continuous support and no atom at zero makes the term
   a candidate if the target has defined draws. The actual test averages
   over single-model spikes and can still refuse zero.
3. For additional scalars inspect included branches for continuous
   variation, distinct fixed shifts and varying scale shifts. Improper
   laws and unsupported density methods limit the tests listed.

## What must not change

These checks cannot establish a finite positive ordinate for a
specific null. [`.point_evidence()`](dot-point_evidence.md) checks the requested point.

## Decisions

None recorded

## Checks

`tests/testthat/test-hypothesis-allocations.R` and `tests/testthat/test-jeffreys.R`
