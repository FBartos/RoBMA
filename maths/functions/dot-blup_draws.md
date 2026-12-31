<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fitted conditional means

Computes fixed, cluster or estimate means for fitted values, residuals and z-plots.

| | |
| --- | --- |
| Function | `.blup_draws()` in [R/estimates.R](../../R/estimates.R) |
| Refers to | [`.effect_draws()`](dot-effect_draws.md), [`.mv_random_shifts()`](dot-mv_random_shifts.md), [`.reconstruct_selection()`](dot-reconstruct_selection.md) |
| Referred to by | [`.effect_draws()`](dot-effect_draws.md), [`.mv_random_shifts()`](dot-mv_random_shifts.md), [`.z_population()`](dot-z_population.md), [`fitted.brma()`](fitted.brma.md), [`residuals.brma()`](residuals.brma.md) |
| Name also occurs in | `.effect_draws()`, `.z_population()`, `fitted.brma()`, `residuals.brma()` |

## Model and estimand of Gaussian shrinkage

For each posterior row, let $`y_i=m_i+b_i\gamma_g+u_i+e_i`$,
with independent $`\gamma_g\sim N(0,1)`$, $`u_i\sim N(0,h_i)`$,
$`h_i=(1-\rho)\tau_i^2`$, $`b_i=\sqrt{\rho}\tau_i`$ and sampling variance
$`s_i^2`$. The target adds the conditional mean of the requested random
terms to `base`, the fixed location with or without the bias shift.
A weight $`w_i`$ counts repetitions of the estimate. Each has its own
$`u_i`$ and sampling error, and all share $`\gamma_g`$. Without selection
the fitted posterior precision of $`\gamma_g`$ is therefore
$`1+\sum_{i\in g}w_i b_i^2/(h_i+s_i^2)`$. With selection the sampled
$`\gamma_g`$ is used instead. $`u_i`$ belongs to one
repetition with sampling variance $`s_i^2`$.

## Derivation

**Step 1.** Always form `delta` as $`r_i=y_i-m_i`$ using `observed`.
Integrating $`u_i`$ gives `variance` $`v_i=h_i+s_i^2`$.

**Step 2.** Expand $`\gamma^2+\sum_{i\in g}w_i(r_i-b_i\gamma)^2/v_i`$.
Its quadratic coefficient is $`1+\sum w_i b_i^2/v_i`$ and its linear
coefficient is $`-2\sum w_i b_i r_i/v_i`$. Hence `between` is

```math
B_i=b_i\frac{\sum_{j\in g} w_j b_j r_j/v_j}{1+\sum_{j\in g} w_j b_j^2/v_j}.
```

**Step 3.** Regress $`u_i`$ on $`r_i-b_i\gamma_g`$ at fixed $`\gamma_g`$, then average
over that effect. Add $`h_i(r_i-B_i)/v_i`$ at estimate depth.
Without clustering take $`b_i=0`$. Known covariance uses
[`.mv_random_shifts()`](dot-mv_random_shifts.md). Selection uses the retained sources and
[`.reconstruct_selection()`](dot-reconstruct_selection.md) where applicable. Count models use
their sampled latent effects.

## What must not change

Keep residuals on the observed scale even when removing bias from the
output. These means omit the conditional variance, which [`.effect_draws()`](dot-effect_draws.md) adds. The weights enter
the cluster effect only, after adding the within-cluster variance.

## Decisions

2026-12-31-weights-repeat-estimate-effects

## Checks

* `tests/testthat/test-estimates.R`
* `tests/testthat/test-zplot-conditioning.R`
* `tests/testthat/test-selection-predictions.R`
