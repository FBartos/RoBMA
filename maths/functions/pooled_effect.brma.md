<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Pooled effect and new true effect

Prepares posterior and predictive distributions for `pooled_effect()`.

| | |
| --- | --- |
| Function | `pooled_effect.brma()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.estimate_rows()`](dot-estimate_rows.md), [`.mixture_intervals()`](dot-mixture_intervals.md), [`.pooled_scale()`](dot-pooled_scale.md) |
| Referred to by | [`.chart_forest()`](dot-chart_forest.md), [`.pooled_scale()`](dot-pooled_scale.md) |
| Name also occurs in | none |

## Model and estimand of the pooled location

For design row $`x_i`$, write $`m_i=x_i^T\beta+b_i`$ where $`b_i`$ is zero
for adjusted or exempt rows and otherwise the signed PET or PEESE
shift. The target is $`g(K^{-1}\sum_i m_i)`$ for output map $`g`$.
A new true effect has law $`N(\bar m,t_*^2)`$ before conversion.

## Derivation

1. Linearity gives $`\bar m=\bar x^T\beta+\bar b`$. Compute `rowMeans(mu)`
   within each draw and transform `pooled`.
2. Pair the original mean with [`.pooled_scale()`](dot-pooled_scale.md) before [`.estimate_rows()`](dot-estimate_rows.md)
   restricts both to the same location event. [`.mixture_intervals()`](dot-mixture_intervals.md)
   inverts the resulting predictive law.

## What must not change

Average rows equally. Mix over posterior draws. Exclude sampling error.

## Decisions

`2026-10-25-pooled-heterogeneity-is-the-mean-sd`

## Checks

* `tests/testthat/test-estimates.R`
