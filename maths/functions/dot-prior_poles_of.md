<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Support and singularities on the displayed scale

Supplies endpoint and pole metadata for [`.prior_density_parts()`](dot-prior_density_parts.md).

| | |
| --- | --- |
| Function | `.prior_poles_of()` in [R/prior-display.R](../../R/prior-display.R) |
| Refers to | [`.prior_density_parts()`](dot-prior_density_parts.md) |
| Referred to by | none |
| Name also occurs in | `.prior_density_parts()` |

## Model and estimand of a transformed prior boundary

For continuous components $`X_i`$ with supports $`[L_i,H_i]`$,
multipliers $`a_i`$ and increasing display transformation $`g`$,
the displayed support is the union of $`g(a_i[L_i,H_i])`$.
The outer bounds enclose this union. A pole is a one-sided divergence
of the continuous density.

## Derivation

1. Sort the two scaled ends per component, map by `.transform_bounds_pair()`
   and take the minimum and maximum. Missing mapped bounds remain open.
2. For a source pole $`x`$ from `BayesTools::bt_law_info()`, map to
   $`g(a_i x)`$ and reverse the approach side for negative `mult`.
   Include declared singularities at the projected offset or upper bound.
3. The displayed ordinate at a regular point is
   $`f_i(x)/(|a_i|g'(a_i x))`$. A vanishing derivative can introduce
   a pole. For the supported families scale locations by `mult`, widths
   by its absolute value and rates by its reciprocal magnitude. Pass
   the scaled law and transformation to `BayesTools::bt_transform_poles()`.
4. For exponentiated odds ratios from Fisher or raw correlations,
   the lower limit is zero when support reaches minus infinity or
   minus one respectively. The helper flags that endpoint from the
   support. Deduplicate by group, location and side.

## What must not change

Bounds do not fill gaps in a mixture. Pole flags guide the grid and carry no mass.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-display.R`
* `tests/testthat/test-graphics.R`
