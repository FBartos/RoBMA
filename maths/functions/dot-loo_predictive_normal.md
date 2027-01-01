<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observation law for deletion diagnostics

`.gaussian_cdf()` and `.gaussian_density()` evaluate this law at `y`.

| | |
| --- | --- |
| Function | `.loo_predictive_normal()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.cluster_terms()`](dot-cluster_terms.md), [`.mv_terms()`](dot-mv_terms.md), [`.sampling_deletion()`](dot-sampling_deletion.md), [`.selection_deletion()`](dot-selection_deletion.md), [`.selection_parts()`](dot-selection_parts.md) |
| Referred to by | [`.studentized()`](dot-studentized.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `.gaussian_cdf()`, `.gaussian_density()`, `.studentized()`, `log_lik.brma()` |

## Model and estimand of the held-out Gaussian observation

At a draw, retain the other observations and the declared context.
For a fresh response at row $`i`$, compute its density and CDF on the
observation scale. Without selection the law is $`N(m_i^*,v_i^*)`$.

## Derivation

1. Use [`.mv_terms()`](dot-mv_terms.md) for known covariance or [`.cluster_terms()`](dot-cluster_terms.md) for a
   shared intercept. `.effect_moments()` averages over the effects on which
   publication is conditioned and over the cluster effects of counts. Otherwise use
   the location and $`v_i^*=s_i^2+u_i^2`$.
2. Without selection evaluate $`\varphi(z)/\sqrt{v_i^*}`$ and $`\Phi(z)`$
   at $`z=(y_i-m_i^*)/\sqrt{v_i^*}`$.
3. For step selection, [`.selection_deletion()`](dot-selection_deletion.md) supplies base Gaussian
   parameters and conditional weights, or the row uses fitted weights.
   Apply [`.selection_parts()`](dot-selection_parts.md) to the density or CDF. Selected moments
   require `.selected_moments()`. With sampling conditioned, [`.sampling_deletion()`](dot-sampling_deletion.md)
   retains the other errors and returns the log density and CDF at the query.

## What must not change

Keep the fitted conditioning data fixed when changing the query.
Likelihood powers never rescale the fresh sampling error.

## Decisions

`2026-10-26-weighted-cluster-loo`

## Checks

`tests/testthat/test-selection-predictions.R`
