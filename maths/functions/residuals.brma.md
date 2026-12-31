<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Outcome and Pearson residuals

Residual summaries for fitted rows. Other modes delegate to
[`.gls_geometry()`](dot-gls_geometry.md) and [`.studentized()`](dot-studentized.md).

| | |
| --- | --- |
| Function | `residuals.brma()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`.blup_draws()`](dot-blup_draws.md), [`.gls_geometry()`](dot-gls_geometry.md), [`.studentized()`](dot-studentized.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of residuals at a specified depth

For observed effect $`y_i`$ and posterior draw $`s`$, let $`m_{si}`$ be
the conditional location from [`.blup_draws()`](dot-blup_draws.md) including the requested
bias terms. Outcome residuals average $`e_{si}=y_i-m_{si}`$.
For Gaussian fits without selection, Pearson residuals average
$`e_{si}/\sqrt{v_{si}}`$ under the original observation law.

## Derivation

1. Keep fixed terms at marginal depth, add fitted cluster effects at
   cluster depth, or retain all fitted effects at estimate depth.
   For ordinary Gaussian clusters with powers $`w_i`$, the shared
   effect update in [`.blup_draws()`](dot-blup_draws.md) uses $`se_i^2/w_i+u_i^2`$
   although the powered likelihood gives $`(se_i^2+u_i^2)/w_i`$,
   where $`u_i^2=(1-\rho)\tau_i^2`$.
2. Start `variance` at $`V_{ii}`$. Independent sampling and fresh random
   deviations add variances. Add total row variance $`\tau_{si}^2`$
   (the diagonal random variance for known V), $`(1-\rho_s)\tau_{si}^2`$
   at cluster depth, or zero at estimate depth.
3. Take column means of `error` or the draw-specific ratios.

## What must not change

Likelihood powers do not divide the Pearson variance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-influence.R`
