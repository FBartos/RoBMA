<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Arithmetic pooled heterogeneity

Reports SDs for `pooled_heterogeneity()`.

| | |
| --- | --- |
| Function | `pooled_heterogeneity.brma()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.block_active()`](dot-block_active.md), [`.pooled_scale()`](dot-pooled_scale.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of component pooling

For independent Gaussian blocks with component SDs $`t_{ij}`$ at row $`i`$,
the pooled SD of a reported group $`B`$ is

```math
K^{-1}\sum_i\sqrt{\sum_{j\in B}t_{ij}^2}.
```

Heterogeneous coefficient models use their common scale anchor here.
The explicit total uses the average random design of [`.pooled_scale()`](dot-pooled_scale.md).

## Derivation

1. Obtain the component SD matrices from `.sd_components()`. Apply
   `rowMeans` to each, or request the projected total.
2. For conditional summaries use [`.block_active()`](dot-block_active.md) on the group's keys
   or heterogeneity inclusion for the total.

## What must not change

Do not average log scales or squared SDs in place of SDs.

## Decisions

`2026-10-25-pooled-heterogeneity-is-the-mean-sd`

## Checks

* `tests/testthat/test-estimates.R`
