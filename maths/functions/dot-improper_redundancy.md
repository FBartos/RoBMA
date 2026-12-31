<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Redundant estimates at zero heterogeneity

Screens the fitted model or a point null for a nonintegrable SD density.

| | |
| --- | --- |
| Function | `.improper_redundancy()` in [R/request.R](../../R/request.R) |
| Refers to | [`.improper_state()`](dot-improper_state.md), [`.zero_order()`](dot-zero_order.md) |
| Referred to by | [`.check_point_null()`](dot-check_point_null.md), [`.check_redundant()`](dot-check_redundant.md) |
| Name also occurs in | `.check_point_null()`, `.check_redundant()` |

## Model and estimand of the singular sampling limit

For $`y\sim N(X\beta,V+t^2 S)`$ and singular `V`, determine
whether any prior state forces a divergent posterior integral as
$`t\downarrow 0`$, optionally under a linear point restriction.
Write $`N`$ for an orthonormal basis of the null space of `V`.

## Derivation

**Step 1.** `.sampling_constraints()` gives `N`. Form the equations
$`N^\top(y-X\beta)=0`$. Check the location model and each
applicable bias regression with its signed SE or variance column
zeroed on exempt rows.

**Step 2.** `.effect_values()` distinguishes atoms from varying coefficients.
A coefficient equal to, or multiplied by, `sd` tends to zero
at fixed primitive parameters. `.joint_states()` enumerates
choices by term. [`.improper_state()`](dot-improper_state.md) removes the constraints
explained by varying coefficients.

**Step 3.** If $`k`$ remaining independent constraints have zero residual
and SD proportional to $`t`$, their density supplies
$`t^{-k}`$. For prior order $`a`$ from [`.zero_order()`](dot-zero_order.md)
the local integral is proportional to

```math
\int_0^\epsilon t^{a-k-1}\,dt.
```

This diverges for $`a\le k`$, including logarithmically at equality.

## What must not change

A negative screen does not prove propriety. Separate component
scales and state counts beyond `limit` bypass this calculation.

## Decisions

None recorded

## Checks

`tests/testthat/test-redundant-estimates.R` and `tests/testthat/test-maths-declared-priors.R`.
