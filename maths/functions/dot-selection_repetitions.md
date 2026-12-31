<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Additional repetitions of weighted selected estimates

Added to the scores given the sampled effects in [`.selection_joint()`](dot-selection_joint.md), [`log_lik.brma()`](log_lik.brma.md) and [`.selection_cluster_score()`](dot-selection_cluster_score.md).

| | |
| --- | --- |
| Function | `.selection_repetitions()` in [R/selection-evaluate.R](../../R/selection-evaluate.R) |
| Refers to | [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.selection_frame()`](dot-selection_frame.md), [`.selection_graph()`](dot-selection_graph.md), [`.selection_joint()`](dot-selection_joint.md), [`.within()`](dot-within.md), [`log_lik.brma()`](log_lik.brma.md), [`rm::selected_repetition()`](rm__selected_repetition.md) |
| Referred to by | [`.selection_cluster_score()`](dot-selection_cluster_score.md), [`.selection_deletion()`](dot-selection_deletion.md), [`.selection_joint()`](dot-selection_joint.md), [`log_lik.brma()`](log_lik.brma.md), [`rm::selected_repetition()`](rm__selected_repetition.md) |
| Name also occurs in | `.selection_cluster_score()`, `.selection_joint()`, `log_lik.brma()` |

## Model and estimand of the repetition scores

A weight $`w_i`$ counts an estimate as $`w_i`$ repetitions, each with its own estimate-level effect and sampling error.
If publication conditions on the estimate-level effect, the draws contain it for one repetition. With $`L_i`$ the
density of a repetition with this effect integrated out, given the other retained effects, the others contribute

```math
(w_i-1)\log L_i.
```

## Derivation

1. Subtract the retained estimate-level effect from `frame$mean`. Its SD is [`.within()`](dot-within.md).
2. Orient outcomes and means by the sign of the selection. [`selected_repetition()`](rm__selected_repetition.md) gives $`\log L_i`$, as in the graph.

## What must not change

This and `.selection_power()` give the density of the graph in [`.selection_graph()`](dot-selection_graph.md).

## Decisions

`2026-12-31-weights-repeat-estimate-effects`

## Checks

`tests/testthat/test-selection-weights.R`
