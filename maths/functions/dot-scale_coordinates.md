<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scale regression coefficients

Supplies the scale table and plot values.

| | |
| --- | --- |
| Function | `.scale_coordinates()` in [R/summary.R](../../R/summary.R) |
| Refers to | none |
| Referred to by | [`.summary_blocks()`](dot-summary_blocks.md) |
| Name also occurs in | `.coefficient_block()`, `.scale_display()` |

## Model and estimand of scale coordinates

For SD $`t\exp(z^T\alpha)`$ report the baseline SD and the changes
in log SD per unit contrast in the requested basis.

## Derivation

1. Put $`(0,\alpha)`$ in `Z`. In raw units apply the coefficient map
   `BayesTools::bt_basis()` for `design`. Its first coordinate $`c`$
   gives baseline $`\exp(\log t+c)`$ for $`t>0`$. Preserve zero otherwise.
2. For slopes multiply the transformed coefficients by each term's
   contrast map. A change $`b`$ multiplies the SD by $`\exp(b)`$.

## What must not change

Only the intercept is exponentiated. A switched-off SD stays zero.

## Decisions

None recorded

## Checks

* `tests/testthat/test-summary.R`
* `tests/testthat/test-estimates.R`
