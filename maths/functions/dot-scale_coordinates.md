<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# SD at the intercept of a scale formula

Supplies the scale table and plot values.

| | |
| --- | --- |
| Function | `.scale_coordinates()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.reported_terms()`](dot-reported_terms.md) |
| Referred to by | [`.summary_blocks()`](dot-summary_blocks.md) |
| Name also occurs in | `.scale_display()` |

## Model and estimand of scale coordinates

For SD $`t\exp(z^T\alpha)`$ report the SD at the origin of the
requested units.

## Derivation

With $`b`$ the first row of the map of `.reporting()` the SD is
$`t\exp(b^T(0,\alpha))`$, and zero for $`t=0`$. [`.reported_terms()`](dot-reported_terms.md) has the slopes.

## What must not change

Only the intercept is exponentiated. A switched-off SD stays zero.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
* `tests/testthat/test-estimates.R`
