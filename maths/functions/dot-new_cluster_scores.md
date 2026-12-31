<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Deleting a count cluster

[`log_lik.brma()`](log_lik.brma.md) uses this integral for a new cluster of pairs.

| | |
| --- | --- |
| Function | `.new_cluster_scores()` in [R/cluster.R](../../R/cluster.R) |
| Refers to | [`.hermite_rule()`](dot-hermite_rule.md), [`.pair_marginal()`](dot-pair_marginal.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`log_lik.brma()`](log_lik.brma.md) |
| Referred to by | [`.hermite_rule()`](dot-hermite_rule.md), [`.pair_marginal()`](dot-pair_marginal.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `log_lik.brma()` |

## Model and estimand of the cluster score

Given global parameters, draw $`Z_g\sim N(0,1)`$ independently per cluster.
For total SD $`\tau_i`$ and between share $`\rho`$, the mean of pair $`i`$ is
$`m_i+b_i Z_g`$ with $`b_i=\tau_i\sqrt\rho`$ and its within SD is
$`\tau_i\sqrt{1-\rho}`$. Let $`l_i(z)`$ be [`.pair_marginal()`](dot-pair_marginal.md) at this
mean, integrating the pair's midpoint and deviation. The target is

```math
\ell_g=\log\int\varphi(z)\exp\left[\sum_{i\in g}l_i(z)\right]\,dz.
```

A direct Gaussian call instead uses `.normal_conditional()`. Given
$`z`$, write $`f_i=N(m_i+b_i z,v_i)`$ for the observation law
and $`h_i`$ for its reporting weight (one for exempt or unselected
rows). Normalizing before raising to the power gives

```math
l_i(z)=w_i[\log f_i(y_i)+\log h_i(y_i)-\log E_{f_i}h_i(Y_i)].
```

The integral averages products of powered factors over a fresh effect.
Public selection scores use [`.selection_cluster_score()`](dot-selection_cluster_score.md). The default
product rule holds the fitted cluster effect fixed and sums the powered
row log scores. Other plans condition on or integrate random sources
as declared. Crossing best-rule events retain outside ranks, and
sampling-conditioned deletion integrates the deleted sampling errors.

## Derivation

**Step 1.** To choose nodes, approximate the effect summaries `y` by independent
normals given $`z`$, with `variance` $`v_i=(1-\rho)\tau_i^2+se_i^2`$.
The quadratic in $`z`$ is $`z^2+\sum_i w_i(y_i-m_i-b_i z)^2/v_i`$.
Equating coefficients with $`q(z-c)^2`$ gives `precision` and `mode`

```math
q=1+\sum_{i\in g}w_i b_i^2/v_i,\qquad c=q^{-1}\sum_{i\in g}w_i b_i(y_i-m_i)/v_i.
```

**Step 2.** With `width` $`d=1/\sqrt q`$, substitute $`z=c+dt`$. At each node
`score` adds the true conditional log scores and $`\log\varphi(z)`$.
Add the [`.hermite_rule()`](dot-hermite_rule.md) log offset, sum on the probability scale
and add $`\log d`$ to the log sum for the Jacobian.

**Step 3.** Accept when successive rules agree within $`10^{-5}`$ log units for
every draw and cluster. Otherwise signal integration failure.

## What must not change

A single node applies to all members. The approximate effect summaries
only locate the nodes. Selection and ordinary Gaussian scores have separate dispatch.

## Decisions

None recorded

## Checks

* `tests/testthat/test-cluster.R`
