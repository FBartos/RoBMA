<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent blocks of sampling covariance

Finds the basis for whitening or rotating the observed rows.

| | |
| --- | --- |
| Function | `.average_blocks()` in [R/gaussian-average.R](../../R/gaussian-average.R) |
| Refers to | [`.average_layout()`](dot-average_layout.md) |
| Referred to by | [`.average_layout()`](dot-average_layout.md) |
| Name also occurs in | `.average_layout()` |

## Model and estimand of the sampling blocks

Rows in different groups must have zero sampling covariance. A
correlated block `W` has positive eigenvalues, with minimum bounding
all variance directions below.

## Derivation

1. Split rows by `group` and reject cross-group entries.
2. For a correlated block compare its smallest and largest eigenvalues.
   A ratio below $`10^{-7}`$ leaves the original sampler in charge.
3. Return the lower bounds and, when requested, the orthogonal bases for
   [`.average_layout()`](dot-average_layout.md). Independent rows keep their own variance bounds.

## What must not change

Apply the screen to the sampling covariance before adding any unknown variances.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
