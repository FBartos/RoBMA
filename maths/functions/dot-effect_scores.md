<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Averaging over the effect of a cluster

[`log_lik.brma()`](log_lik.brma.md) uses these integrals to delete clusters and estimates of count models and of selection models whose
publication depends on each estimate alone. [`.cluster_terms()`](dot-cluster_terms.md) has the closed form without selection.

| | |
| --- | --- |
| Function | `.effect_scores()` in [R/cluster.R](../../R/cluster.R) |
| Refers to | [`.cluster_terms()`](dot-cluster_terms.md), [`.hermite_rule()`](dot-hermite_rule.md), [`.pair_marginal()`](dot-pair_marginal.md), [`log_lik.brma()`](log_lik.brma.md) |
| Referred to by | [`.pair_marginal()`](dot-pair_marginal.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `log_lik.brma()` |

## Model and estimand of scores averaged over the cluster effect

Given global parameters, draw $`Z_g\sim N(0,1)`$ independently per cluster. The mean of row $`i`$ is
$`m_i+b_i Z_g`$ with $`b_i=\tau_i\sqrt\rho`$ and its within SD is $`\tau_i\sqrt{1-\rho}`$. Other selection models
with one random intercept on which publication is conditioned have their own SDs of this effect and of the remaining
effects, and its groups instead of the clusters.
Let $`l_i(z)`$ be the log likelihood of the row at this mean, including its weight $`w_i`$ as a power.
For counts it is [`.pair_marginal()`](dot-pair_marginal.md), which integrates the pair's midpoint and deviation. For normal outcomes with
density $`f_i=N(m_i+b_i z,v_i)`$ and reporting weight $`h_i`$ (one for exempt rows),

```math
l_i(z)=w_i[\log f_i(y_i)+\log h_i(y_i)-\log E_{f_i}h_i(Y_i)].
```

For a set $`A`$ of rows of one cluster define

```math
I(A)=\log\int\varphi(z)\exp\left[\sum_{i\in A}l_i(z)\right]\,dz,\qquad I(\emptyset)=0.
```

Deleting cluster $`g`$ has the score $`\log p(y_g\mid\theta)=I(g)`$. Deleting estimate $`i`$ has the score
$`\log p(y_i\mid y_{g\setminus i},\theta)=I(g)-I(g\setminus i)`$.

## Derivation

**Step 1.** To choose nodes, approximate the effect summaries `y` by independent normals given $`z`$, with `variance`
$`v_i=(1-\rho)\tau_i^2+se_i^2`$. The quadratic in $`z`$ is $`z^2+\sum_{i\in A} w_i(y_i-m_i-b_i z)^2/v_i`$.
Equating coefficients with $`q(z-c)^2`$ gives `precision` and `mode`

```math
q=1+\sum_{i\in A}w_i b_i^2/v_i,\qquad c=q^{-1}\sum_{i\in A}w_i b_i(y_i-m_i)/v_i.
```

**Step 2.** With `width` $`d=1/\sqrt q`$, substitute $`z=c+dt`$. At each node add the log likelihoods of the rows and
$`\log\varphi(z)`$. Add the [`.hermite_rule()`](dot-hermite_rule.md) log offset, sum on the probability scale and add $`\log d`$ for
the Jacobian.

**Step 3.** Accept when successive rules agree within $`10^{-5}`$ log units for every draw and set. Otherwise signal
integration failure.

**Step 4.** The effect given the other rows has a density proportional to $`\varphi(z)\exp[\sum_{j\in g\setminus i}l_j(z)]`$.
`summary` averages the predictive law of row $`i`$ over it: means, second moments and both tails. These
averages come from the nodes of $`I(g\setminus i)`$ and have to agree within $`10^{-4}`$.

## What must not change

A single node applies to all rows of a set. The approximate effect summaries only locate the nodes. Each set has its
own nodes, because one precise estimate can determine the effect and its deletion then leaves a much wider law.
The weight is a power of the normalized row likelihood. The predictive law of a new row has no power.

## Decisions

`2027-01-01-loo-averages-over-effects`, `2026-10-26-weighted-cluster-loo`

## Checks

* `tests/testthat/test-cluster.R`
* `tests/testthat/test-loo-effects.R`
