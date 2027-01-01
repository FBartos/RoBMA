<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scale at the reported intercept

Evaluates the scale baseline for heterogeneity tables and random coordinates.

| | |
| --- | --- |
| Function | `.baseline_scale_draw()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.intercept_scales()`, `summary_heterogeneity.brma()` |

## Model and estimand of baseline heterogeneity

Let $`\tau(x)=t\exp(z(x)^T\alpha)`$ with $`t\ge0`$. The target
is the SD at zero non-intercept columns of the reporting design.

## Derivation

1. Set the intercept of `Z` to zero to isolate slopes. In raw units
   transform these coefficients with `BayesTools::bt_basis()` on `design`.
   If the induced intercept is $`c`$, the new log intercept is $`\log t+c`$.
2. Compute `sd` times $`\exp(c)`$ directly, preserving zero. The fitted
   basis has $`c=0`$ and is also used if the converted SDs are nonfinite.
   Multiply root scales by square roots of block shares where applicable.

## What must not change

This baseline depends on the reported origin. Pooling uses observed rows.

## Decisions

`2026-12-29-heterogeneity-at-the-scale-intercept`

## Checks

* `tests/testthat/test-estimates.R`
