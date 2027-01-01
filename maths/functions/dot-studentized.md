<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Leave-one-out predictive residuals

`rstudent.brma()` and [`influence.brma()`](influence.brma.md) use estimate deletion.

| | |
| --- | --- |
| Function | `.studentized()` in [R/influence.R](../../R/influence.R) |
| Refers to | [`.loo_predictive_normal()`](dot-loo_predictive_normal.md), [`.selection_step()`](dot-selection_step.md), [`influence.brma()`](influence.brma.md) |
| Referred to by | [`influence.brma()`](influence.brma.md), [`residuals.brma()`](residuals.brma.md) |
| Name also occurs in | `influence.brma()`, `rstudent.brma()` |

## Model and estimand of the predictive probability transform

For draw $`s`$ let $`F_s`$ be the observation CDF given the retained
data and context for estimate $`i`$, with moments $`m_s,v_s`$.
With normalized deletion `weights` $`w_s`$ approximate the predictive
law by $`F=\sum_s w_s F_s`$. Report the residual from its mean, its SD
and $`z=\Phi^{-1}(F(y_i))`$.

## Derivation

**Step 1.** [`.loo_predictive_normal()`](dot-loo_predictive_normal.md) supplies Gaussian deletion moments or
integrated tails. For counts use the descriptive normal approximation
with variance $`se_i^2+\tau_{si,\mathrm{within}}^2`$ at a given cluster effect.
`.effect_moments()` averages it over the effect given the other estimates.

**Step 2.** For step selection, orient $`t=b y`$ with direction $`b=\pm1`$.
[`.selection_step()`](dot-selection_step.md) integrates the density proportional to
$`h_s(t)=\omega_{sj}N(t;b\mu_s,\sigma_s^2)`$ in interval $`j`$,
with cutpoints `se` times the declared z boundaries. Divide tail
integrals by $`\int h_s(t)dt`$ via `log_mass`. Reflect the mean and
exchange the tails for negative direction. Use supplied conditional
weights when the other outcomes affect the event.

**Step 3.** For each tail probability $`p_s`$ compute `.log_total()` of
$`\log w_s+\log p_s`$ by subtracting the maximum before exponentiating.
Use the smaller tail, negating the quantile for the upper tail.

**Step 4.** Total expectation and variance give

```math
c=m_1+\sum_s w_s(m_s-m_1),\qquad \mathrm{se}^2=\sum_s w_s[v_s+(m_s-c)^2].
```

`resid` is $`y_i-c`$.

## What must not change

Use unpowered observation tails and moments. The ratio of residual to
predictive SD need not equal the normal quantile.

## Decisions

`2026-10-26-weighted-cluster-loo`

## Checks

* `tests/testthat/test-influence.R`
