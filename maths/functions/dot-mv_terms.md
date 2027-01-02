<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint density and conditional moments with known sampling covariance

Evaluate the Gaussian law separately on independent dependency blocks.

| | |
| --- | --- |
| Function | `.mv_terms()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.mv_covariance()`](dot-mv_covariance.md), [`.rank_one_terms()`](dot-rank_one_terms.md), [`rm_mv_terms()`](rm_mv_terms.md) |
| Referred to by | [`.effect_scores()`](dot-effect_scores.md), [`.loo_predictive_normal()`](dot-loo_predictive_normal.md), [`.rank_one_terms()`](dot-rank_one_terms.md), [`.rotated_graph()`](dot-rotated_graph.md), [`.target_log_lik()`](dot-target_log_lik.md), [`rm_mv_terms()`](rm_mv_terms.md) |
| Name also occurs in | `.loo_predictive_normal()`, `.sampling_scores()`, `.target_log_lik()` |

## Model and estimand of the multivariate normal score

Given global parameters, integrate all Gaussian random effects. Each block
has $`Y\sim N_k(m,M)`$, with the bias shift in $`m`$ and
$`M=V+ZGZ^\top`$ from [`.mv_covariance()`](dot-mv_covariance.md). Return the full log density
or each mean and variance given all other coordinates.

## Derivation

**Step 1.** Pass `partition`, `kernel`, `weights`, `tau` and any scale `owner` to
[`rm_mv_terms()`](rm_mv_terms.md). Write $`r=y-m`$, $`M=LL^\top`$.
Whiten by solving $`Lz=r`$. The inverse Jacobian contributes
$`-\sum_j\log L_{jj}`$ to each block's log density

```math
-\tfrac12(k\log(2\pi)+z^\top z)-\sum_j\log L_{jj}.
```

**Step 2.** Sum blocks for `joint`. Otherwise expand the quadratic with
$`Q=L^{-\top}L^{-1}`$. Changing $`y_i`$ by $`h`$ adds
$`2h(Qr)_i+h^2 Q_{ii}`$. Completing the square gives

```math
\mathrm{mean}_i=y_i-(Qr)_i/Q_{ii},\qquad \mathrm{variance}_i=1/Q_{ii}.
```

**Step 3.** [`.rank_one_terms()`](dot-rank_one_terms.md) computes the same targets for a diagonal plus one factor.

## What must not change

Kernel weights are covariance coefficients. Keep retained neighbors in
the conditioning set even if fitting sampled their effects explicitly.

## Decisions

None recorded

## Checks

`tests/testthat/test-component-scale.R`
