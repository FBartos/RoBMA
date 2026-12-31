<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random coefficient weights for a marginal setting

Selects the random design to use in the predictive variance.

| | |
| --- | --- |
| Function | `.marginal_plan_q()` in [R/marginal.R](../../R/marginal.R) |
| Refers to | [`.marginal_design_matrix()`](dot-marginal_design_matrix.md), [`.marginal_scale()`](dot-marginal_scale.md) |
| Referred to by | [`.marginal_scale()`](dot-marginal_scale.md) |
| Name also occurs in | `.marginal_scale()` |

## Model and estimand of the marginal random design

For a new random vector $`b`$ with covariance $`G`$, the random
contribution at the averaged design is $`q^\top b`$. For a formula
design $`q`$ is the average design row. For indexed coefficients it
averages the coordinates compatible with the active indices.
Not stated for a partially specified multi-axis index with missing
combinations. The implementation weights only matching fitted cells.

## Derivation

**Step 1.** For a formula use `.marginal_design_spec()` and
[`.marginal_design_matrix()`](dot-marginal_design_matrix.md) with the averaged factors. For an index
take the set $`A`$ of fitted cells matching every active axis,
or all cells if none is active. Average their unit vectors to obtain

```math
q_i=\frac{\mathbf{1}\{i\in A\}}{|A|}.
```

**Step 2.** For a single matched index this selects one coordinate.
With no match and all axes specified, homogeneous CS, AR and CAR
have a common diagonal variance, so the first coordinate suffices.
Other unmatched designs return `NULL`.

## What must not change

The same vector $`b`$ contributes across the averaged levels.
Their covariances enter [`.marginal_scale()`](dot-marginal_scale.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-marginal-pi.R`
