<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Paired likelihood at sampled local effects

Compute the joint factor used for evidence before integrating any auxiliaries.

| | |
| --- | --- |
| Function | `.pair_log_rows()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.pair_marginal()`](dot-pair_marginal.md) |
| Referred to by | [`.count_graph()`](dot-count_graph.md), [`.midpoint()`](dot-midpoint.md), [`.target_log_lik()`](dot-target_log_lik.md), [`Pair::evaluate()`](Pair__evaluate.md) |
| Name also occurs in | `.target_log_lik()` |

## Model and estimand of the paired count likelihood

Given the cluster location $`c_i`$, residual SD $`u_i`$ and
$`\theta_i\sim N(0,1)`$, the log odds ratio or log incidence rate ratio is
$`d_i=c_i+u_i\theta_i`$. Arms are conditionally independent given this
contrast and a single midpoint $`m_i`$. The target is their joint log
mass times the case power $`w_i`$.

## Derivation

**Step 1.** Set `half` to $`d_i/2`$. Use $`\eta_1=m_i+d_i/2,\eta_2=m_i-d_i/2`$.
For OR, `midpoint` is $`\mathrm{logit}(\pi_i)`$ and $`p_j=\mathrm{logit}^{-1}(\eta_j)`$.
For IRR it is $`\phi_i`$ and $`\lambda_j=n_j e^{\eta_j}`$, with exposure $`n_j`$.

**Step 2.** For raw events $`x_j`$ the two `arm` functions use respectively

```math
f_j={n_j\choose x_j}p_j^{x_j}(1-p_j)^{n_j-x_j},\qquad f_j=e^{-\lambda_j}\lambda_j^{x_j}/x_j!.
```

**Step 3.** Return $`w_i(\log f_1+\log f_2)`$. The link evaluates a likelihood
at fixed coordinates and changes no integration measure.

## What must not change

[`.pair_marginal()`](dot-pair_marginal.md) instead integrates the powered pair for deletion.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-sampling-graph.R`
