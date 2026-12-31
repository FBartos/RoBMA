<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent coordinates of latent effects

Records the prior and index of each auxiliary variable used by [`.compile()`](dot-compile.md).

| | |
| --- | --- |
| Function | `.latent_plan()` in [R/variance.R](../../R/variance.R) |
| Refers to | [`.compile()`](dot-compile.md), [`.midpoint()`](dot-midpoint.md) |
| Referred to by | none |
| Name also occurs in | `.resolve()` |

## Model and estimand of auxiliary priors

For each cluster use $`\gamma_g\sim N(0,1)`$. For paired counts
also use independent $`\theta_i\sim N(0,1)`$ and one shared arm
midpoint per study. The contrast is

```math
\delta_i=\mu_i+t_i(\sqrt{\rho}\gamma_{g_i}+\sqrt{1-\rho}\theta_i),
```

with $`\rho=0`$ and the cluster term omitted without clusters.

## Derivation

1. `add` gives each independent coordinate a separate index and law.
   For ordinary Gaussian rows the within deviation integrates into
   the row variance in [`.compile()`](dot-compile.md).
2. [`.midpoint()`](dot-midpoint.md) supplies `pi` on the probability scale (uniform
   by default) or `phi` on the log-rate scale (normal centered at
   the pooled log rate with default SD one). The arm predictors
   add and subtract $`\delta_i/2`$ around the logit or log rate.

## Decisions

None recorded

## Checks

`tests/testthat/test-target-kernels.R`.
