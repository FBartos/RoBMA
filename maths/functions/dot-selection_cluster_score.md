<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint deletion of a cluster given sampled errors

Provides the cluster columns of [`log_lik.brma()`](log_lik.brma.md) if publication conditions on the sampling errors.
[`.effect_scores()`](dot-effect_scores.md) serves all other selection models.

| | |
| --- | --- |
| Function | `.selection_cluster_score()` in [R/selection-cluster.R](../../R/selection-cluster.R) |
| Refers to | [`.cluster_sampling_score()`](dot-cluster_sampling_score.md), [`.cluster_terms()`](dot-cluster_terms.md), [`.effect_scores()`](dot-effect_scores.md), [`.sampling_scores()`](dot-sampling_scores.md), [`log_lik.brma()`](log_lik.brma.md) |
| Referred to by | [`.cluster_sampling_score()`](dot-cluster_sampling_score.md), [`.selection_repetitions()`](dot-selection_repetitions.md), [`log_lik.brma()`](log_lik.brma.md) |
| Name also occurs in | `log_lik.brma()` |

## Model and estimand of selected cluster scores

For a cluster $`g`$ the target at a draw is $`\log p(y_g|y_{-g},c)`$, averaged over the sampling errors of its estimates and over
all their random effects, on which publication is conditioned or not. [`.sampling_scores()`](dot-sampling_scores.md) has the model and the context $`c`$.

## Derivation

1. At draws in which publication does not depend on the results, [`.cluster_terms()`](dot-cluster_terms.md) has the normal law without random effects and errors.
2. If estimates share effects on which publication is conditioned, `.set_scores()` averages over them, the errors and the
   effects of single estimates together.
3. Otherwise the scores add over the events, because all shared effects are in the covariance $`G`$ of an event.
   [`.cluster_sampling_score()`](dot-cluster_sampling_score.md) integrates the errors. Effects of single estimates are part of these errors.

## What must not change

Delete the whole cluster jointly. Preserve the outside publication event. A sum of estimate deletion scores generally differs.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

* `tests/testthat/test-cluster.R`
* `tests/testthat/test-loo-random-effects.R`
