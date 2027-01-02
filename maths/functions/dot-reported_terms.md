<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Draws of the reported regression coefficients

Evaluates the rows of each term for tables, draws and influence diagnostics.

| | |
| --- | --- |
| Function | `.reported_terms()` in [R/coefficient-coding.R](../../R/coefficient-coding.R) |
| Refers to | [`.map_contributions()`](dot-map_contributions.md) |
| Referred to by | [`.scale_coordinates()`](dot-scale_coordinates.md), [`.share_target()`](dot-share_target.md), [`.summary_blocks()`](dot-summary_blocks.md) |
| Name also occurs in | `.coded_draws()`, `.coefficient_block()`, `.component_scale_display()`, `.scale_display()`, `.summary_blocks()` |

## Model and estimand of reported regression coefficients

For fitted coefficients $`\beta`$ of `design` with contributions
$`\gamma_j=m_j\beta_j`$ report $`LB\gamma`$. The map $`B`$ gives the
requested predictor units and $`L`$ the effects of factor levels or the
design columns. In a scale formula $`\gamma=\beta`$ are changes in log SD.

## Derivation

1. `BayesTools::bt_coefficients()` returns $`LB`$ as `matrix`, with the names
   and axes of its rows. `.reporting()` gives the design and $`B`$, with rows for
   terms that the formula leaves out and original units need.
2. In original units [`.map_contributions()`](dot-map_contributions.md) multiplies the location columns by
   $`m_j`$ and `.mapped_projection()` the draws by these weights.
3. A share of an ordered factor is not linear in the coefficients. Its draws are
   those of its monitor. They come from the prior where the term is excluded.

## What must not change

Transform the draws of all coefficients jointly.

## Decisions

`2027-01-01-two-modes-of-factor-summaries`

## Checks

* `tests/testthat/test-coefficient-coding.R`
* `tests/testthat/test-draws.R`
