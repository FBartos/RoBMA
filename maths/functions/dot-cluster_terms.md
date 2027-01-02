<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Deletion scores of a clustered Gaussian model

Scores and predictive moments with the cluster effect integrated out, for normal
outcomes with `cluster`, without `V` and without a publication tilt. Used by
`log_lik()`, LOO, WAIC, `rstudent()` and the marginal likelihood.

| | |
| --- | --- |
| Function | `.cluster_terms()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.between_share()`](dot-between_share.md), [`.bias_shift()`](dot-bias_shift.md), [`.study_scales()`](dot-study_scales.md) |
| Referred to by | [`.bridge_likelihood()`](dot-bridge_likelihood.md), [`.effect_scores()`](dot-effect_scores.md), [`.loo_predictive_normal()`](dot-loo_predictive_normal.md), [`.score_target()`](dot-score_target.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `.bridge_likelihood()`, `.loo_predictive_normal()`, `.sampling_scores()`, `.selection_cluster_score()`, `log_lik.brma()` |

## Model and estimand of clustered normal scores

For one posterior draw $`\theta`$, estimate $`i`$ in cluster $`g`$ has

```math
y_i \mid \gamma_g, \theta \sim \mathrm{N}(m_i + b_i \gamma_g,\; v_i), \qquad \gamma_g \sim \mathrm{N}(0, 1),
```

```math
b_i = \tau_i \sqrt{\rho}, \qquad v_i = (1 - \rho)\,\tau_i^2 + \mathrm{se}_i^2.
```

The location $`m_i`$ includes the moderators and the PET or PEESE term, and $`\tau_i`$ is
the total SD of the row. For mapped blocks substitute the fitted shares
from [`.between_share()`](dot-between_share.md) and `.within_share()` for $`\rho`$ and $`1-\rho`$. Write
$`f_i(\gamma)`$ for the density of $`y_i`$ given $`\gamma_g = \gamma`$ and $`\varphi`$ for the
standard normal density. The likelihood weight $`w_i > 0`$ raises the
complete factor $`f_i`$ to a power. The cluster score is

```math
\ell_g = \log \int \varphi(\gamma) \prod_{i \in g} f_i(\gamma)^{w_i} \, d\gamma.
```

The estimate score conditions on the other estimates of its cluster.

```math
\ell_{i \mid g \setminus i} = \log \mathrm{E}\left[ f_i(\gamma)^{w_i} \mid y_{g \setminus i}, \theta \right], \qquad p(\gamma \mid y_{g \setminus i}, \theta) \propto \varphi(\gamma) \prod_{k \in g \setminus i} f_k(\gamma)^{w_k}.
```

The predictive moments are the mean and variance of a new outcome $`\tilde y_i`$ given
$`y_{g \setminus i}`$ and $`\theta`$.

## Derivation

[`.bias_shift()`](dot-bias_shift.md) supplies $`m_i`$ and [`.study_scales()`](dot-study_scales.md) supplies $`\tau_i`$.

**Step 1.** A power of a normal density is a scaled normal density. With $`r_i = y_i - m_i`$
(`r`) and $`p_i = w_i / v_i`$ (`precision`),

```math
f_i(\gamma)^{w_i} = c_i\, \mathrm{N}(r_i;\; b_i \gamma,\; 1/p_i), \qquad \log c_i = \tfrac{1}{2}\left[(1 - w_i) \log(2 \pi v_i) - \log w_i\right],
```

where $`\log c_i`$ is `offsets`.

**Step 2.** Completing the square gives the posterior of $`\gamma`$ given a set $`A`$ of rows,

```math
\gamma \mid y_A, \theta \sim \mathrm{N}(\hat\gamma_A,\; 1/q_A), \qquad q_A = 1 + \sum_{k \in A} p_k b_k^2, \qquad \hat\gamma_A = \frac{1}{q_A} \sum_{k \in A} p_k b_k r_k,
```

with $`p_k b_k^2`$ in `diag_part`, $`p_k b_k r_k`$ in `rhs` and $`q_A`$ in `q`.

**Step 3.** For `joint`, take $`A=g`$. Integrating the centered quadratic
gives $`\sqrt{2\pi/q_g}`$, canceling the standard normal constant
and leaving the following cluster score.

```math
\ell_g = -\tfrac{1}{2} \left[ \log q_g + \hat\gamma_g^2 + \sum_{i \in g} \left( p_i (r_i - b_i \hat\gamma_g)^2 + w_i \log(2 \pi v_i) \right) \right].
```

**Step 4.** For $`A=g\setminus i`$, convolution adds $`b_i^2/q_A`$
to the variance of the powered kernel in step 1.

```math
\ell_{i \mid g \setminus i} = \log c_i + \log \mathrm{N}\left( r_i - b_i \hat\gamma_{g \setminus i};\; 0,\; \frac{v_i}{w_i} + \frac{b_i^2}{q_{g \setminus i}} \right).
```

**Step 5.** For a fresh observation the same convolution starts from $`v_i`$.

```math
\mathrm{E}[\tilde y_i] = m_i + b_i \hat\gamma_{g \setminus i}, \qquad \mathrm{Var}[\tilde y_i] = v_i + \frac{b_i^2}{q_{g \setminus i}}.
```

## What must not change

* Integrate after raising the row density to its power.
* $`\log c_i`$ stays in the score. Without it, models with different $`v_i`$ are not comparable.
* Deletion sets $`w_i`$ to zero, even for an integer power above one.
* The predictive variance always contains the original $`v_i`$.
* The code sums over the other rows. $`\ell_g - \ell_{g \setminus i}`$ is the same number,
  but subtracts two large ones.

## Decisions

`2026-10-26-weighted-cluster-loo`

## Checks

* `maths/checks/sampling-graph.wl`
* `tests/testthat/test-maths-sampling-graph.R`
