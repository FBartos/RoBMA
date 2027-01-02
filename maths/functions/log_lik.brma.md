<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Deletion factors for estimates and clusters

Each column supplies a draw-wise log score for one deletion.

| | |
| --- | --- |
| Function | `log_lik.brma()` in [R/evaluate.R](../../R/evaluate.R) |
| Refers to | [`.cluster_terms()`](dot-cluster_terms.md), [`.effect_scores()`](dot-effect_scores.md), [`.loo_predictive_normal()`](dot-loo_predictive_normal.md), [`.normal_log_rows()`](dot-normal_log_rows.md), [`.sampling_scores()`](dot-sampling_scores.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.selection_deletion()`](dot-selection_deletion.md) |
| Referred to by | [`.effect_scores()`](dot-effect_scores.md), [`.refresh_evidence()`](dot-refresh_evidence.md), [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.selection_deletion()`](dot-selection_deletion.md), [`.selection_repetitions()`](dot-selection_repetitions.md) |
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
midpoint and deviation at cluster effect $`g`$. Without clusters
`.count_scores()` gives $`\log A_i`$. With clusters [`.effect_scores()`](dot-effect_scores.md) gives

```math
\log\int\varphi(g)\prod_{i\in D}A_i(g)\,dg
```

for a deleted cluster, and the difference of two such integrals, with and without
the estimate, for a deleted estimate.

**Step 3.** [`.effect_scores()`](dot-effect_scores.md) also averages over the random effects on which publication is conditioned.
`.mv_group_scores()` deletes the levels of a grouping factor without selection.

**Step 4.** If publication conditions on the sampling errors, [`.sampling_scores()`](dot-sampling_scores.md) averages over the errors and all random effects of a
deleted estimate given the errors of the others, and [`.selection_cluster_score()`](dot-selection_cluster_score.md) over those of a deleted cluster.

**Step 5.** If publication is conditioned on no effects, [`.selection_deletion()`](dot-selection_deletion.md) gives the conditional
Gaussian and remaining step weights of an estimate. For best selection cap the candidate
rank at the best eligible retained rank in its publication. Apply any
permitted power to the normalized factor.

## What must not change

The `retained_context` and deletion partition matter for comparisons.
Do not reuse full-data draws of integrated effects as deleted-data draws.

## Decisions

`2027-01-01-loo-averages-over-effects`, `2026-10-26-weighted-cluster-loo`

## Checks

`tests/testthat/test-loo-effects.R`, `tests/testthat/test-cluster.R`, `tests/testthat/test-parity-review.R`
and `tests/testthat/test-maths-sampling-graph.R`
