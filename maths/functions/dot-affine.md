<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Affine contrast and its inclusion event

Combines the two sides of a comparison in common coordinates.

| | |
| --- | --- |
| Function | `.affine()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.hypothesis_source()`](dot-hypothesis_source.md) |
| Referred to by | [`.hypothesis_source()`](dot-hypothesis_source.md) |
| Name also occurs in | `.hypothesis_source()` |

## Model and estimand of a contrast

Under either the prior or posterior, each side is
$`c+w^\top\theta`$, where $`\theta`$ holds fitted coordinates
or a single declared scalar. For relation $`\mathcal R`$ between
left and right, test

```math
(w_L-w_R)^\top\theta\ \mathcal R\ (c_R-c_L).
```

For an interval subtract the middle expression's offset from both bounds.
A conditional test concerns inclusion of the resulting quantity.

## Derivation

1. `BayesTools::bt_affine()` uses the operand resolver `label`, including
   the current marginal `row` for the dot. Store `weights`, `offset`
   and, for named gates, separate coefficient vectors in `parts`.
   Keep the declared operand identities and their multipliers in
   `declared_base` and `declared_scale` to recognize changes of units.
2. `.affine_scale()` multiplies coefficients and offset by a scalar.
   `.affine_sum()` adds offsets and combines like coordinates. In
   `.add_coordinates()`, opposing terms cancel numerically if
   $`|x+y|\le 4\epsilon\max(|x|,|y|)`$ for machine precision
   $`\epsilon`$. An isolated small coefficient remains.
3. Add `parts` within each term before summing across terms. If exactly
   one named term remains, retain its `gate` even if changing the origin
   added other coordinates. Otherwise let the final nonzero coordinates
   determine contributors. Marginal cells use the final weights directly.
4. [`.hypothesis_source()`](dot-hypothesis_source.md) subtracts the right side by scaling it by
   minus one. It drops cancelled dynamic coordinates before checking
   for products requiring a joint prior.

## What must not change

Subtract levels within the same joint draw. For two marginal rows with
a common intercept, the intercept cancels and cannot open the event.

## Decisions

None recorded

## Checks

`tests/testthat/test-target-identity.R` and `tests/testthat/test-maths-marginal-means.R`
