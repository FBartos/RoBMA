<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint deletion of a cluster given sampled errors

Provides the cluster columns of [`log_lik.brma()`](log_lik.brma.md) if publication conditions on the sampling errors.
[`.effect_scores()`](dot-effect_scores.md) serves all other selection models.

| | |
| --- | --- |
| Function | `.selection_cluster_score()` in [R/selection-cluster.R](../../R/selection-cluster.R) |
| Refers to | [`.cluster_sampling_score()`](dot-cluster_sampling_score.md), [`.cluster_terms()`](dot-cluster_terms.md), [`.effect_scores()`](dot-effect_scores.md), [`log_lik.brma()`](log_lik.brma.md) |
| Referred to by | [`.cluster_sampling_score()`](dot-cluster_sampling_score.md), [`.selection_repetitions()`](dot-selection_repetitions.md) |
| Name also occurs in | `log_lik.brma()` |

## Model and estimand of selected cluster scores

For a cluster $`g`$, the target at a draw is
$`\log p(y_g|y_{-g},\text{retained context})`$. Conditional random
effects shift the mean. Integrated within and shared effects contribute
their respective terms to the Gaussian covariance:

```math
G_{ij}=\tau_i\tau_j[(1-\rho)1_{i=j}+\rho 1_{g_i=g_j}].
```

Include only integrated terms. Remove the errors in the deleted cluster.

## Derivation

1. Classify each draw before splitting events.
   If selection is inactive, all bin weights agree or all eligible
   integrated variances vanish, [`.cluster_terms()`](dot-cluster_terms.md) integrates both random
   effects, including those the help says to hold fixed. Otherwise
   [`.cluster_sampling_score()`](dot-cluster_sampling_score.md) retains the declared random context.
   The attributes `sampled` and `averaged_branches` record this for WAIC. They follow from the declared bias models, not from the
   ones that the draws visited.
2. Independence makes joint log scores additive over the events.

## What must not change

Delete the whole cluster jointly. Preserve the outside publication event,
the distinction between retained and integrated effects, and the separate
ordinary cluster route. A sum of estimate deletion scores generally differs.

## Decisions

None recorded

## Checks

`tests/testthat/test-cluster.R`.
