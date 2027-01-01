<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Pointwise posterior bands

Computes Harrell-Davis limits for continuous regression and z density curves.

| | |
| --- | --- |
| Function | `.chart_hd()` in [R/plots-core.R](../../R/plots-core.R) |
| Refers to | none |
| Referred to by | [`.chart_regplot()`](dot-chart_regplot.md), [`.z_slices()`](dot-z_slices.md) |
| Name also occurs in | `.chart_regplot()`, `.chart_zlines()` |

## Model and estimand of curve quantiles

For each grid column let $`x_{(i)}`$ be the sorted values of a function
of $`n`$ posterior draws. The Harrell-Davis estimate at $`0<p<1`$
averages the empirical quantile at a random probability
$`U\sim\mathrm{Beta}((n+1)p,(n+1)(1-p))`$.

## Derivation

1. With a draw budget, `.chart_rows()` takes evenly spaced rounded
   row indices, or the central row for a budget of one.
2. The empirical quantile is $`x_{(i)}`$ on $`((i-1)/n,i/n]`$.
   Difference the beta CDF at `fractions` to obtain `weights` $`w_i`$.
3. Since $`\sum_i w_i=1`$, the weighted quantile equals
   $`a+\sum_i w_i(x_{(i)}-a)`$ for the middle order statistic `anchor`.

## What must not change

Sort each grid column separately. These are pointwise posterior
quantiles. Predictive intervals invert a predictive mixture.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
* `tests/testthat/test-zplot.R`
