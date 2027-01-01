<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Support with singular sampling covariance

Distinguishes a singular likelihood at positive SD from divergence at zero.

| | |
| --- | --- |
| Function | `.check_redundant()` in [R/request.R](../../R/request.R) |
| Refers to | [`.improper_redundancy()`](dot-improper_redundancy.md), [`.random_constraints()`](dot-random_constraints.md) |
| Referred to by | [`.mv_plan()`](dot-mv_plan.md), [`.random_constraints()`](dot-random_constraints.md) |
| Name also occurs in | `.resolve()` |

## Model and estimand of the joint covariance support

For positive semidefinite $`V,S`$ and $`t>0`$, a full-dimensional
normal likelihood requires $`V+t^2 S`$ positive definite.

## Derivation

1. A zero quadratic form of the sum requires both forms to vanish.
   Hence [`.random_constraints()`](dot-random_constraints.md) must span all `ncol(N)` directions
   of `.sampling_constraints()`.
2. For each enumerated common-scale slope state, refuse if the
   maximum rank over three probes is deficient. Then test the SD
   integral at zero with [`.improper_redundancy()`](dot-improper_redundancy.md) and warn if the
   model passes both screens.
3. Singular states can pass because the rank screen uses the first
   representative share without testing closed allocation gates,
   and separate component scales skip both screens here.

## Decisions

None recorded

## Checks

`tests/testthat/test-redundant-estimates.R`.
