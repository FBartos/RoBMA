<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sampling covariance on retained Gaussian rows

Used during model preparation before adding random-effect covariance.

| | |
| --- | --- |
| Function | `.gaussian_inputs()` in [R/rows.R](../../R/rows.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.resolve()` |

## Model and estimand of sampling uncertainty

Conditional on true effects $`\theta`$, pre-selection sampling has law
$`Y\sim N(\theta,V)`$. For the common row selection matrix $`S`$, the
fitted observations have mean $`S\theta`$ and covariance $`SVS^\top`$.

## Derivation

1. For a known factor write the error as $`Lz+e`$ with independent
   standard normal factors and residual covariance $`\mathrm{diag}(d)`$.
   Thus `V` is `tcrossprod(loading)` plus `diag(diagonal)`.
   A list gives independent diagonal blocks. Variance vectors specify
   diagonal covariance.
2. `.training_frame()` intersects the subset with complete required
   inputs, omitting rows missing both uncertainty measures.
   `.retained_gaussian_rows()` restricts both axes of $`V`$ to the same
   rows and uses $`se_i=\sqrt{V_{ii}}`$. With separate `vi` and `sei`,
   `.gaussian_se()` checks agreement wherever both are observed and
   uses `sqrt(vi)` when available, falling back to `sei`.

## What must not change

Preserve original order and structured index distances. Standard errors
are marginal even when observations are correlated.

## Decisions

None recorded

## Checks

* `tests/testthat/test-retained-rows.R`
* `tests/testthat/test-model-resolution.R`
