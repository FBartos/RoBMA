<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Deletion score for a pair of counts

`.count_scores()` retains the fitted cluster shift when present.
[`.new_cluster_scores()`](dot-new_cluster_scores.md) supplies a fresh shared shift instead.

| | |
| --- | --- |
| Function | `.pair_marginal()` in [R/paired.R](../../R/paired.R) |
| Refers to | [`.hermite_rule()`](dot-hermite_rule.md), [`.new_cluster_scores()`](dot-new_cluster_scores.md), [`.pair_profile()`](dot-pair_profile.md), [`rm_pair_scores()`](rm_pair_scores.md) |
| Referred to by | [`.hermite_rule()`](dot-hermite_rule.md), [`.midpoint_rule()`](dot-midpoint_rule.md), [`.new_cluster_scores()`](dot-new_cluster_scores.md), [`.pair_log_rows()`](dot-pair_log_rows.md), [`.pair_profile()`](dot-pair_profile.md), [`rm_pair_scores()`](rm_pair_scores.md) |
| Name also occurs in | `.count_scores()`, `.new_cluster_scores()` |

## Model and estimand of the weighted pair

At a given draw let $`\theta=m+sZ`$, $`Z\sim N(0,1)`$, with `location`
$`m`$ and `within` SD $`s`$. Independently draw one midpoint $`M`$ from
`midpoint`. Write $`x=\mathrm{logit}(M)`$ for binomial data and $`x=M`$
for Poisson log rates. Given these variables the arms are independent,
with $`\eta_1=x+\theta/2`$, $`\eta_2=x-\theta/2`$. For totals or exposures
$`n_j`$ their masses are respectively

```math
f_j={n_j\choose y_j}\frac{\exp(y_j\eta_j)}{(1+\exp\eta_j)^{n_j}},\qquad f_j=\frac{\exp[-n_j e^{\eta_j}](n_j e^{\eta_j})^{y_j}}{y_j!}.
```

With likelihood weight $`w`$ the pair counts as $`w`$ repetitions, each with
its own $`(M,Z)`$. The row contributes $`w\log E_{M,Z}[f_1 f_2]`$.

## Derivation

**Step 1.** `input` passes counts, totals or exposures to
[`rm_pair_scores()`](rm_pair_scores.md). Add $`\sum_j\log f_j`$ including the factorials
to the log prior. A point prior fixes the midpoint. For an untruncated
binomial beta prior with shapes $`a,b`$, the Jacobian
$`dM/dx=M(1-M)`$ gives the log density

```math
a\log M+b\log(1-M)-\log B(a,b).
```

An untruncated normal prior on the Poisson log rate contributes
$`-(x-a)^2/(2b^2)-\log b-\log(2\pi)/2`$ for mean $`a`$ and SD $`b`$.
Other laws, including truncated beta and normal priors, use normalized
prior quantiles in `.midpoint_grid()` with the midpoint fixed at each node.
Draws at which that grid does not converge use [`.pair_profile()`](dot-pair_profile.md).

**Step 2.** Add $`-(Z^2+\log(2\pi))/2`$ if $`s>0`$. Omit fixed dimensions.
For the resulting log integrand $`h`$, center at its numerical mode $`c`$.
Factor the negative Hessian there as $`R^\top R`$ with upper triangular
$`R`$ (diagonal `rx`, `rz` and off-diagonal `cross`).

**Step 3.** At nodes $`t`$ of the product rule evaluate $`h(c+R^{-1}t)`$.
Add the [`.hermite_rule()`](dot-hermite_rule.md) offsets for each free coordinate, take the
log of the sum of exponentials and subtract $`\log|\det R|`$ for the
change of variables. Require successive adaptive log scores to differ
by less than $`2\times10^{-6}`$. With no free coordinates return the
log mass. Draws at which this fails use [`.pair_profile()`](dot-pair_profile.md).

**Step 4.** `.weight_rows()` multiplies the log score of each row by $`w`$.

## What must not change

The arms share both latent variables. The weight applies after both
integrals, never to the likelihood given them.

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

* `tests/testthat/test-count-weights.R`
* `tests/testthat/test-cluster.R`
* `tests/testthat/test-midpoint-grid.R`
* `tests/testthat/test-maths-likelihood.R`
* `tests/testthat/test-maths-likelihood-reference.R`
