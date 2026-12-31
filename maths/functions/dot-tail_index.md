<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Tail orders for the propriety checks

Identifies which prior tails can offset growth of the integrated likelihood.

| | |
| --- | --- |
| Function | `.tail_index()` in [R/jeffreys.R](../../R/jeffreys.R) |
| Refers to | none |
| Referred to by | [`.check_improper()`](dot-check_improper.md) |
| Name also occurs in | `.check_improper()`, `.check_informed()`, `.selection_propriety()` |

## Model and estimand of the prior moment threshold

For a proper scalar prior on $`X`$, use the threshold
$`a=\sup\{p>0:E|X|^p<\infty\}`$, or the corresponding threshold
of the positive or negative part for a specified `side`.

## Derivation

1. A finite mixture moment sums nonnegative component moments, so
   take the minimum index. An absent law gives infinity.
2. For structured laws use infinity only for the light cases recognized
   by `.light_tails()` (fixed-scale ridge or ordered light parts).
   Otherwise use zero as a conservative flag.
3. For ordinary laws a bounded requested side gives infinity before
   `BayesTools::bt_tail_index()` assigns zero to improper laws.

## What must not change

The light-tail screen is stricter than finiteness of polynomial moments.
For example a log weight may need an exponential moment.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`.
