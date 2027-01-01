<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Equal-tail interval probabilities

| | |
| --- | --- |
| Function | `.chart_probs()` in [R/plots-core.R](../../R/plots-core.R) |
| Refers to | none |
| Referred to by | [`.chart_forest()`](dot-chart_forest.md) |
| Name also occurs in | `.chart_forest()`, `.chart_qq()`, `.chart_radial()`, `.chart_regplot()` |

## Model and estimand of central interval coverage

For coverage `level` of $`L`$ percent, the lower and upper quantile
probabilities are $`(100-L)/200`$ and $`(100+L)/200`$.

## Derivation

Split the excluded mass equally between the tails. Evaluating
$`1/2\pm L/200`$ can round the lower probability above an empirical
jump, skipping its atom in a forest prediction interval.

## What must not change

At a jump use the first value whose cumulative mass reaches the target.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R` (ordinary study limits)
