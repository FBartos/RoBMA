<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Location columns of the fitted regression

Identifies coefficients and switches on the stored predictor basis.

| | |
| --- | --- |
| Function | `.gaussian_location()` in [R/gaussian-joint.R](../../R/gaussian-joint.R) |
| Refers to | none |
| Referred to by | [`.average_location()`](dot-average_location.md), [`.gaussian_joint_plan()`](dot-gaussian_joint_plan.md) |
| Name also occurs in | `.average_location()`, `.gaussian_joint_plan()` |

## Model and estimand of the location block

Write the fitted location as $`o+X\beta`$, with ungated constants in
$`o`$. Each free column has an independent normal prior with declared
mean and SD, possibly switched to zero with its term.

## Derivation

1. Match the fitted `X` to the stored design. Multiply the fixed
   columns by their prior point values to form `fixed_offset`.
2. Keep the remaining columns in order. Match their identifiers to the
   active sites and assign the same `group` to all columns sharing a gate.
3. Read `mean`, `sd` and `inclusion` from these bindings. Centering and
   contrasts are already in the fitted design.

## What must not change

An excluded coefficient is zero. A fixed coefficient behind a switch is not a constant offset. Reject shared gates with outside descendants.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
