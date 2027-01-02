<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observation graph for the fitted posterior

Combine the resolved mean, variance and publication models.

| | |
| --- | --- |
| Function | `.compile()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.count_graph()`](dot-count_graph.md), [`.jeffreys_code()`](dot-jeffreys_code.md), [`.multivariate_graph()`](dot-multivariate_graph.md), [`.normal_log_rows()`](dot-normal_log_rows.md), [`.observation_code()`](dot-observation_code.md), [`.random_graph()`](dot-random_graph.md), [`.selection_graph()`](dot-selection_graph.md) |
| Referred to by | [`.bias_model_jumps()`](dot-bias_model_jumps.md), [`.count_graph()`](dot-count_graph.md), [`.fit_request()`](dot-fit_request.md), [`.gaussian_intercept_monitors()`](dot-gaussian_intercept_monitors.md), [`.jeffreys_code()`](dot-jeffreys_code.md), [`.latent_plan()`](dot-latent_plan.md), [`.pair_profile()`](dot-pair_profile.md), [`PairRepetitions::logDensity()`](PairRepetitions__logDensity.md) |
| Name also occurs in | `.fit_request()` |

## Model and estimand of the fitted outcome distribution

For a fitted contrast $`y_i`$ with known sampling SD $`s_i`$, the
Gaussian working scale is the supplied GEN value, standardized mean
difference (SMD), Fisher transformed correlation (ZCOR), risk difference
(RD), or log ratio of odds (OR), risks (RR), hazards (HR) or incidence
rates (IRR). The estimand is the posterior under the declared priors and
the likelihood on that scale. Raw OR and IRR arms use [`.count_graph()`](dot-count_graph.md).
For independent Gaussian errors given retained effects,

```math
y_i\mid\gamma,\beta,\tau_i\sim N(m_i,v_i),\quad m_i=x_i^\top\beta+b_i\gamma_{g(i)}+\delta_i,\quad v_i=s_i^2+u_i^2.
```

Here $`\delta_i`$ is the signed PET or PEESE offset. Selection tilts
this base law. Known sampling covariance permits joint Gaussian blocks.

## Derivation

**Step 1.** `eta` is the fixed predictor. `spread` is the row SD or constant
`tau`. With standard normal cluster innovations, between and within
variance shares $`B,W`$ give $`b_i=\tau_i\sqrt B`$ and
$`u_i=\tau_i\sqrt W`$. Without clusters use $`B=0,W=1`$.
`linear` includes the cluster contribution. The scalar path factors
constant loadings out of the loop. `prec` is $`1/v_i`$.

**Step 2.** For power $`w_i`$, let $`f_i`$ be the unselected normal density
and $`C_i=1/(\sqrt{2\pi}s_i)`$ its data-only upper bound. Observing
a Poisson zero of mean $`\lambda_i`$ contributes $`(f_i/C_i)^{w_i}`$ for

```math
\lambda_i=-w_i\log(f_i/C_i)=\tfrac{w_i}{2}\left[\log(1+u_i^2/s_i^2)+(y_i-m_i)^2/v_i\right].
```

[`.normal_log_rows()`](dot-normal_log_rows.md) retains the full constant outside fitting.

**Step 3.** [`.observation_code()`](dot-observation_code.md) handles ordinary and selected row nodes.
[`.selection_graph()`](dot-selection_graph.md) builds declared joint reporting events.
With correlated outcomes [`.multivariate_graph()`](dot-multivariate_graph.md) or [`.random_graph()`](dot-random_graph.md)
represents the same marginal covariance under the chosen parameterization.

**Step 4.** Pass design, equations, data, alternative and null priors, scales,
auxiliaries, monitors and any improper-prior declaration to
`BayesTools::bt_regression()`. [`.jeffreys_code()`](dot-jeffreys_code.md) supplies the SD law
before selection when requested.

## What must not change

Preserve the measured response scale. No density transformation of supplied
log ratios or Fisher values is made. Apply publication powers after normalization.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R` and `tests/testthat/test-cluster.R`
