<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Typical sampling variance

Provides the regression reference for relative heterogeneity.

| | |
| --- | --- |
| Function | `.reference_variance()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | none |
| Referred to by | [`summary_heterogeneity.brma()`](summary_heterogeneity.brma.md) |
| Name also occurs in | `summary_heterogeneity.brma()` |

## Model and estimand of typical variance

For independent sampling errors with $`S=\mathrm{diag}(s_i^2)`$
and fitted design $`X`$, put $`W=S^{-1}`$ and let $`P`$ denote the
residual precision of weighted least squares. The typical variance
is $`(K-\mathrm{rank}(X))/\mathrm{tr}(P)`$.

## Derivation

1. Keep the fitted location columns and append only the member's
   signed PET or PEESE column with exempt entries zero.
2. QR of $`W^{1/2}X`$ gives an orthonormal residual basis $`Q`$ with
   `df` columns. Whitening, projecting and mapping back gives
   $`P=W^{1/2}QQ^TW^{1/2}`$. Its trace is the sum of squares of
   `residual_space` divided rowwise by `a`'s SEs.

## What must not change

Use sampling SEs without case powers. A supplied sampling covariance or
invalid SEs make every reference missing. A represented design with zero
residual degrees of freedom makes only its own references missing. `I2`
and `H2` then average over the other models, and are omitted without any.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-prediction.R`
* `tests/testthat/test-estimates.R`
