<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Regression predictions at moderator settings

Computes the line, credible limits and predictive bands for `regplot.brma()`.

| | |
| --- | --- |
| Function | `.chart_regplot()` in [R/plots-regplot.R](../../R/plots-regplot.R) |
| Refers to | [`.chart_conditioned()`](dot-chart_conditioned.md), [`.chart_hd()`](dot-chart_hd.md) |
| Referred to by | none |
| Name also occurs in | `.chart_prepare()` |

## Model and estimand of regression bands

For design point $`x`$ and reference SE $`s`$ let $`m_d=x^T\beta_d`$
plus any requested signed PET or PEESE offset at posterior draw $`d`$.
The line summarizes $`m_d`$. A new true effect has law $`N(m_d,t_d^2)`$.
A sampling band adds variance $`s^2`$ and optional reporting selection.
For counts this sampling band is a descriptive normal approximation.

## Derivation

1. Vary `mod` and optionally `by`. Numeric groups use the mean and
   one SD on either side when variable. Hold other numeric variables
   at their means and factors at their first levels. Use the SE or
   square root of the variance on a precision axis, otherwise the
   override, design precision or median observed SE, in that order.
2. Pass the fit and `newdata` to `BayesTools::bt_formula_at()`.
   Add the signed slopes times `reference` or its square. Average
   `mu` across draws. Use empirical quantiles for categorical settings
   and [`.chart_hd()`](dot-chart_hd.md) for continuous credible bands.
3. Evaluate marginal SDs at those same rows. Pass `mu` and `tau` to
   [`.chart_conditioned()`](dot-chart_conditioned.md) with zero SE for true effects. Only sampling
   bands add `reference` and reporting weights. A retained cluster
   puts its SD outside the reporting normalizer.
4. Transform the mean and endpoints separately. Order each pair.
   Default point sizes linearly map inverse sampling variances into
   `plim`, giving zero-SE observations priority if present.

## What must not change

Keep precision predictors synchronized. A credible band summarizes
location uncertainty alone. Predictive bands average CDFs before inversion.

## Decisions

None recorded

## Checks

* `tests/testthat/test-plots.R`
* `tests/testthat/test-plotting-core-migration.R`
