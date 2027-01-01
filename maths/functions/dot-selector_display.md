<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance allocation in a plot

Projects a named allocation onto posterior values, events and support.

| | |
| --- | --- |
| Function | `.selector_display()` in [R/plot-selectors.R](../../R/plot-selectors.R) |
| Refers to | [`.block_active()`](dot-block_active.md) |
| Referred to by | [`.random_display()`](dot-random_display.md) |
| Name also occurs in | `.component_display()`, `.random_display()` |

## Model and estimand of a plotted allocation

For independent Gaussian blocks with reported variances $`v_j`$,
target set $`B`$ and enclosing split $`S`$, the variance is
$`V_B=\sum_{j\in B}v_j`$, the SD $`\sqrt{V_B}`$ and the share
$`V_B/V_S`$ on $`V_S>0`$. Inclusion and definition are separate.

## Derivation

1. Resolve the owning and denominator blocks. Use `.random_quantities()`
   or sum `.block_variances()` on the intercept scales. Mark a share
   missing when `total` is zero.
2. Use the unconditional and conditional scalar projections for
   definition, atoms and inclusion. The fallback uses [`.block_active()`](dot-block_active.md)
   for SDs and `.share_active()` for splits. A gated share requires
   an active target and at least one active competitor in its split.
   A closed path contributes zero. A complete split with equal path
   multipliers $`m`$ has fixed variance $`mt^2`$ at fixed root
   $`t`$ since all fractions sum to one.
3. Fractions lie in $`[0,1]`$. Bound a whole SD using the lower and upper
   root limits times the corresponding extremes of $`\sqrt m`$.
   Partial sums may approach zero. Square the limits for variances.
   The roots are at the fitted origin, without a shift from the scale slopes.

## What must not change

Keep global and nested splits distinct. A zero denominator must not
produce a zero-valued atom.

## Decisions

* `2027-01-01-adjusted-heterogeneity-at-the-mean`

## Checks

* `tests/testthat/test-round2-architecture.R`
* `tests/testthat/test-graphics.R`
