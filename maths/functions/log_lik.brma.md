<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Deletion factors for estimates and clusters

Each column supplies a draw-wise log score for one deletion.

| | |
| --- | --- |
| Function | `log_lik.brma()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.cluster_terms()`](dot-cluster_terms.md), [`.loo_predictive_normal()`](dot-loo_predictive_normal.md), [`.new_cluster_scores()`](dot-new_cluster_scores.md), [`.normal_log_rows()`](dot-normal_log_rows.md), [`.sampling_deletion()`](dot-sampling_deletion.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.selection_deletion()`](dot-selection_deletion.md), [`.selection_repetitions()`](dot-selection_repetitions.md) |
| Referred to by | [`.new_cluster_scores()`](dot-new_cluster_scores.md), [`.refresh_evidence()`](dot-refresh_evidence.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.selection_deletion()`](dot-selection_deletion.md), [`.selection_repetitions()`](dot-selection_repetitions.md) |
| Name also occurs in | none |

## Model and estimand of the deletion matrix

Let $`D`$ be one retained estimate (both arms for counts) or an explicit
cluster. Given global and retained latent context $`t`$, score the log
factor lost on deleting $`D`$. For a normalized law this is
$`\log p(y_D\mid y_{-D},t)`$. For powered rows remove the entire
powered factor. The corresponding raw importance ratio is proportional
to $`\exp(-\ell_D)`$ by cancellation in Bayes' formula.

## Derivation

**Step 1.** For independent Gaussian rows use [`.normal_log_rows()`](dot-normal_log_rows.md). A shared intercept
uses [`.cluster_terms()`](dot-cluster_terms.md). Known covariance uses the conditional normal
density from [`.loo_predictive_normal()`](dot-loo_predictive_normal.md) for each estimate.

**Step 2.** For counts let $`A_i(g)`$ be the weighted pair, integrated over its own
midpoint and deviation at cluster effect $`g`$. `.count_scores()`
gives $`\log A_i(g)`$ at the fitted effect. [`.new_cluster_scores()`](dot-new_cluster_scores.md) gives

```math
\log\int\varphi(g)\prod_{i\in D}A_i(g)\,dg.
```

**Step 3.** For selected estimates retain the random effects declared as conditioned.
With sampling conditioned, [`.sampling_deletion()`](dot-sampling_deletion.md) integrates the deleted
error given the other errors. Condition the Gaussian errors and integrated
effects separately even when the selection tilt cancels.

**Step 4.** With sampling integrated, [`.selection_deletion()`](dot-selection_deletion.md) gives the conditional
Gaussian and remaining step weights. For best selection cap the candidate
rank at the best eligible retained rank in its publication. Apply any
permitted power to the normalized factor. For a retained estimate-level effect this is one
repetition, and [`.selection_repetitions()`](dot-selection_repetitions.md) adds the others with the effect integrated out. Simple row selection uses
[`.normal_log_rows()`](dot-normal_log_rows.md) given fitted effects. For clusters,
[`.selection_cluster_score()`](dot-selection_cluster_score.md) preserves outside competitors.

## What must not change

The `retained_context` and deletion partition matter for comparisons.
Do not reuse full-data draws of integrated effects as deleted-data draws.

## Decisions

`2026-10-26-weighted-cluster-loo`

## Checks

`tests/testthat/test-cluster.R`, `tests/testthat/test-parity-review.R`
and `tests/testthat/test-maths-sampling-graph.R`
