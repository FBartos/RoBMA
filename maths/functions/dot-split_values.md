<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Realized fraction of retained variance

| | |
| --- | --- |
| Function | `.split_values()` in [R/scalar-evaluate.R](../../R/scalar-evaluate.R) |
| Refers to | [`.allocation_share()`](dot-allocation_share.md) |
| Referred to by | [`.scalar_projection()`](dot-scalar_projection.md) |
| Name also occurs in | `.scalar_plan()`, `.scalar_projection()` |

## Model and estimand of the sampled share

For selected indices $`S`$ and remaining eligible indices $`O`$,
the share is $`U=W_S/(W_S+W_O)`$, where $`W_A=\sum_{i\in A}W_i`$
and the retained total is positive.

## Derivation

Sum squared independent SDs or the weights from `.stick_weights()`
in `left` and `right`, then divide `left` by their sum. For a single
fraction use the draw or its complement, as in [`.allocation_share()`](dot-allocation_share.md).

## What must not change

Excluded siblings contribute to neither sum.

## Decisions

None recorded

## Checks

`tests/testthat/test-density.R`.
