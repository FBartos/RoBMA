<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random-effect covariance before observing the estimates

Returns the covariance of latent deviations at one draw of the model parameters.

| | |
| --- | --- |
| Function | `.latent_cov()` in [R/variance.R](../../R/variance.R) |
| Refers to | [`.between_share()`](dot-between_share.md), [`.mv_covariance()`](dot-mv_covariance.md), [`.mv_plan()`](dot-mv_plan.md), [`.sampling_cov()`](dot-sampling_cov.md) |
| Referred to by | [`.posterior_direction()`](dot-posterior_direction.md) |
| Name also occurs in | `.normal_change()`, `.ordinate_plan()` |

## Model and estimand of the latent row covariance

Conditional on parameter draw `i`, integrate the Gaussian deviations
in the underlying model. With independent standard normals shared
by cluster and unique to each row,

```math
u_j=t_j(\sqrt{b}\gamma_{g_j}+\sqrt{w}\theta_j),\qquad T_{jk}=t_jt_k(b\,1_{\{g_j=g_k\}}+w\,1_{\{j=k\}}).
```

## Derivation

1. Independence removes the mixed products. [`.between_share()`](dot-between_share.md)
   and `.within_share()` supply $`b,w`$. Set the diagonal of
   `cross` to their sum and multiply by the outer product of
   `tau`. With no dependence use $`\mathrm{diag}(t_j^2)`$.
2. For a general multivariate plan pass the root or component SDs
   and `.mv_weights()` to [`.mv_covariance()`](dot-mv_covariance.md) with sampling disabled
   to obtain the random part of [`.mv_plan()`](dot-mv_plan.md).

## What must not change

Exclude [`.sampling_cov()`](dot-sampling_cov.md) and preserve zero shares. A closed gate
can make $`b+w<1`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R`.
