<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Influence table and remaining heterogeneity

Combines [`.studentized()`](dot-studentized.md), [`.cook_value()`](dot-cook_value.md), [`.deletion_moments()`](dot-deletion_moments.md),
[`.covratio_values()`](dot-covratio_values.md) and [`.gls_geometry()`](dot-gls_geometry.md) where available.

| | |
| --- | --- |
| Function | `influence.brma()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`.cook_value()`](dot-cook_value.md), [`.covratio_values()`](dot-covratio_values.md), [`.deletion_moments()`](dot-deletion_moments.md), [`.gls_geometry()`](dot-gls_geometry.md), [`.studentized()`](dot-studentized.md) |
| Referred to by | [`.cook_value()`](dot-cook_value.md), [`.covratio_values()`](dot-covratio_values.md), [`.studentized()`](dot-studentized.md) |
| Name also occurs in | none |

## Model and estimand of deleted heterogeneity

For fits without known V, `tau.del` estimates the deleted posterior
mean of the RMS total SD on the remaining design $`A_i`$.

## Derivation

Take the root within each draw and average with its deletion weights,

```math
\sum_s w_{si}\sqrt{|A_i|^{-1}\sum_{j\in A_i}\tau_{sj}^2}.
```

## What must not change

Not stated for an empty design. After deletion of the sole row the
RMS is undefined and the code averages its original SD with deletion weights.

## Decisions

`2026-10-25-pooled-heterogeneity-is-the-mean-sd`

## Checks

* `tests/testthat/test-influence.R`
