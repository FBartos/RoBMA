<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Support points requiring separate ordered density calculations

[`.ordinate_result()`](dot-ordinate_result.md) partitions a grid before building the conditional plans.

| | |
| --- | --- |
| Function | `.ordered_special_point_groups()` in [R/density-merge.R](../../R/density-merge.R) |
| Refers to | [`.ordinate_result()`](dot-ordinate_result.md) |
| Referred to by | [`.ordered_2val_endpoint_corners()`](dot-ordered_2val_endpoint_corners.md), [`.ordinate_result()`](dot-ordinate_result.md) |
| Name also occurs in | `.ordinate_result()` |

## Model and estimand of ordered support points

For an ordered posterior contrast $`D+\sum_j T_j c_j^\top P_j`$
with scalar part $`D`$, the continuous density at a support boundary
uses its limit from within the support. Identify grid positions at an
exact offset or a nonzero product extreme where a different conditional
integral can be required.

## Derivation

**Step 1.** `.ordered_contrast_info()` separates the ordered terms.
`BayesTools::bt_linear_coordinates()` maps the model and remaining
weights to scalar coordinates. Keep rows without moving scalars and
group by their deterministic values `sc_x`, giving $`D=w^\top x`$.

**Step 2.** For a one-sign contrast touching zero, include the offset if the
nonzero group shape exceeds one or equals one with finite total
inverse moment. For mixed signs check the total inverse moment.
For shared totals also consider the union of used increments with
shape above one and a nonempty unused group.

**Step 3.** For one random ordered unit with a moving total, add finite two- or
three-weight corners.
`BayesTools::bt_exact_sum_prods()` forms the negated residuals from
paired weights and coordinates, appending $`(s_e,t_e)`$ for a corner
and $`(-1,y)`$ for the grid value. The helpers reverse the sign.

```math
r_0=y-D,\qquad r_e=y-D-s_et_e.
```

Assign each position to its first exact zero residual. The remainder
shares a bulk plan. [`.ordinate_result()`](dot-ordinate_result.md) restores the original order.

## What must not change

These groups partition evaluation positions, not posterior draws.
Retain duplicate positions and distinguish nearby interior points.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordered-levels.R`.
