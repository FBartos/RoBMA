<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observed z histogram

Prepares histogram bars for the z plot.

| | |
| --- | --- |
| Function | `.chart_hist()` in [R/zplot.R](../../R/zplot.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.chart_prepare()`, `.chart_zplot()` |

## Model and estimand of observed z density

Each observed $`z_i=y_i/s_i`$ has empirical mass $`1/N`$.
A bar represents its interval's share of all observations.

## Derivation

1. Insert signed reporting cutoffs into `grid`. Count displayed
   values in right-closed bins, including the lowest endpoint.
2. Divide `counts` by $`N`$ and the actual bin widths. The sum of
   areas is $`1-N_{\rm outside}/N`$.

## What must not change

Keep observations outside the displayed range in the denominator.

## Decisions

None recorded

## Checks

* `tests/testthat/test-zplot.R`
