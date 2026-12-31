<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian likelihood along ordered directions

The joint ordered plans reuse this quadratic when only location changes.

| | |
| --- | --- |
| Function | `.row_pure_gaussian_info()` in [R/density-ordered-support.R](../../R/density-ordered-support.R) |
| Refers to | [`.conditional_loglik()`](dot-conditional_loglik.md) |
| Referred to by | [`.ordered_joint_tu_plan()`](dot-ordered_joint_tu_plan.md), [`.ordered_joint_uv_zero_plan()`](dot-ordered_joint_uv_zero_plan.md), [`.ordered_joint_wu_zero_eval()`](dot-ordered_joint_wu_zero_eval.md) |
| Name also occurs in | `.ordered_joint_tu_plan()`, `.ordered_joint_uv_zero_plan()`, `.ordered_joint_wu_zero_eval()` |

## Model and estimand of the Gaussian row kernel

Given the cluster effects and nuisance parameters, independent observations
have $`Y_i\sim N(m_i,v_i)`$ with $`v_i=\mathrm{se}_i^2+\tau_{w,i}^2`$.
The mean includes the cluster and bias shifts. For likelihood powers
$`w_i`$, the target at location displacement $`d`$ is

```math
\ell(d)=-\tfrac12\sum_i w_i[\log(2\pi v_i)+(y_i-m_i-d_i)^2/v_i].
```

## Derivation

**Step 1.** [`.conditional_loglik()`](dot-conditional_loglik.md) gives `ll0` at zero. Set `resid0` to
$`r=y-m`$ and `inv_var` to the diagonal of $`H`$ with entries
$`w_i/v_i`$. Expansion gives

```math
\ell(d)=\ell(0)+d^\top Hr-d^\top Hd/2.
```

**Step 2.** For a completed square with mean $`\mu`$ and SD $`\sigma`$,
`.log_norm_01_mass()` computes
$`\log[\Phi((1-\mu)/\sigma)-\Phi(-\mu/\sigma)]`$.
Reflect both bounds when the mean is below zero and subtract on
the log scale. `.logsumexp_w()` combines log terms $`l_j`$ as
$`m+\log\sum_j\exp(l_j-m)`$ with $`m=\max_j l_j`$ for finite maxima.

## What must not change

This shortcut requires a Normal family, no sampling covariance matrix
`V`, no selection plan and no active selection branch. A change in log
SD also changes the Normal constants and requires the full likelihood.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-ordered-tests.R`.
