<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint deletion of a selected cluster

Provides cluster columns of [`log_lik.brma()`](log_lik.brma.md) for the specialized cluster model.

| | |
| --- | --- |
| Function | `.selection_cluster_score()` in [R/selection-cluster.R](../../R/selection-cluster.R) |
| Refers to | [`.cluster_sampling_score()`](dot-cluster_sampling_score.md), [`.cluster_terms()`](dot-cluster_terms.md), [`.normal_log_rows()`](dot-normal_log_rows.md), [`.selection_repetitions()`](dot-selection_repetitions.md), [`log_lik.brma()`](log_lik.brma.md) |
| Referred to by | [`.cluster_sampling_score()`](dot-cluster_sampling_score.md), [`.new_cluster_scores()`](dot-new_cluster_scores.md), [`.selection_repetitions()`](dot-selection_repetitions.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `log_lik.brma()` |

## Model and estimand of selected cluster scores

For a cluster $`g`$, the target at a draw is
$`\log p(y_g|y_{-g},\text{retained context})`$. Conditional random
effects shift the mean. Integrated within and shared effects contribute
their respective terms to the Gaussian covariance:

```math
G_{ij}=\tau_i\tau_j[(1-\rho)1_{i=j}+\rho 1_{g_i=g_j}].
```

Include only integrated terms. Each Gaussian publication block is
weighted by the product of eligible weights or by the weight at the
smallest eligible p-value per publication, and divided by its expected
weight. With conditioned sampling, remove the errors in the deleted cluster.

## Derivation

**Step 1.** Split each independent event block into deleted `rows` and `outside`.
With sampling integrated, Gaussian blocks in different clusters are
independent given the context. Retained product weights cancel. For
best selection `.cluster_event_args()` caps each candidate rank at the
best eligible observed rank outside. For resulting weight $`w`$,
`.selection_native()` contributes

```math
\log\phi_{G+S^2}(y-\mu)+\log w(y)-\log E[w(Y)],
```

where $`S`$ is diagonal with the deleted SEs and the expectation
uses the deleted Gaussian base. Independent scalar scores from
[`.normal_log_rows()`](dot-normal_log_rows.md) can be summed directly.

**Step 2.** With sampling conditioned, classify each draw before splitting events.
If selection is inactive, all bin weights agree or all eligible
integrated variances vanish, [`.cluster_terms()`](dot-cluster_terms.md) integrates both random
effects, including those the help says to hold fixed. Otherwise
[`.cluster_sampling_score()`](dot-cluster_sampling_score.md) retains the declared random context.

**Step 3.** Independence makes joint log scores additive. Multiply each event
contribution by its case power where admitted (independent singletons).
If the draws contain the estimate-level effects, this power is one, and
[`.selection_repetitions()`](dot-selection_repetitions.md) adds $`(w_i-1)\log L_i`$ for each estimate of the cluster.

## What must not change

Delete the whole cluster jointly. Preserve the outside publication event,
the distinction between retained and integrated effects, and the separate
ordinary cluster route. A sum of estimate deletion scores generally differs.

## Decisions

None recorded

## Checks

`tests/testthat/test-cluster.R`.
