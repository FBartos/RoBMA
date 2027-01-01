<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Paired likelihood at sampled local effects

Compute the joint factor used for evidence before integrating any auxiliaries.

| | |
| --- | --- |
| Function | `.pair_log_rows()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.count_graph()`](dot-count_graph.md), [`.pair_marginal()`](dot-pair_marginal.md), [`rm::pair_profile_integral()`](rm__pair_profile_integral.md) |
| Referred to by | [`.count_graph()`](dot-count_graph.md), [`.midpoint()`](dot-midpoint.md), [`.target_log_lik()`](dot-target_log_lik.md), [`Pair::evaluate()`](Pair__evaluate.md), [`PairRepetitions::logDensity()`](PairRepetitions__logDensity.md), [`rm::pair_profile_integral()`](rm__pair_profile_integral.md) |
| Name also occurs in | `.target_log_lik()` |

## Model and estimand of the paired count likelihood

Given the cluster location $`c_i`$, residual SD $`u_i`$ and
$`\theta_i\sim N(0,1)`$, the log odds ratio or log incidence rate ratio is
$`d_i=c_i+u_i\theta_i`$. Arms are conditionally independent given this
contrast and a single midpoint $`m_i`$. A weight $`w_i`$ counts the pair
as $`w_i`$ repetitions with their own $`(m_i,\theta_i)`$. The sampled
coordinates belong to one of them. The target is its joint log mass plus
that of the others with their coordinates integrated out.

## Derivation

**Step 1.** Set `half` to $`d_i/2`$. Use $`\eta_1=m_i+d_i/2,\eta_2=m_i-d_i/2`$.
For OR, `midpoint` is $`\mathrm{logit}(\pi_i)`$ and $`p_j=\mathrm{logit}^{-1}(\eta_j)`$.
For IRR it is $`\phi_i`$ and $`\lambda_j=n_j e^{\eta_j}`$, with exposure $`n_j`$.

**Step 2.** For raw events $`x_j`$ the two `arm` functions use respectively

```math
f_j={n_j\choose x_j}p_j^{x_j}(1-p_j)^{n_j-x_j},\qquad f_j=e^{-\lambda_j}\lambda_j^{x_j}/x_j!.
```

**Step 3.** Return $`\log f_1+\log f_2+(w_i-1)\log E[f_1f_2]`$, with the last term
from [`pair_profile_integral()`](rm__pair_profile_integral.md), as in the graph. The link evaluates a likelihood
at fixed coordinates and changes no integration measure.

## What must not change

This is the density of the graph in [`.count_graph()`](dot-count_graph.md). For deletion
[`.pair_marginal()`](dot-pair_marginal.md) instead integrates all repetitions.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-maths-sampling-graph.R` and `tests/testthat/test-count-weights.R`
