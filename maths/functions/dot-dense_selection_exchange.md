<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# When to use auxiliary observations for selection

Chooses a correction for [`.sampler_groups()`](dot-sampler_groups.md) from the declared model.

| | |
| --- | --- |
| Function | `.dense_selection_exchange()` in [R/sampler-plan.R](../../R/sampler-plan.R) |
| Refers to | [`.sampler_groups()`](dot-sampler_groups.md), [`.selection_graph()`](dot-selection_graph.md), [`rm::sel::exchange_correction()`](rm__sel__exchange_correction.md) |
| Referred to by | none |
| Name also occurs in | `.sampler_groups()` |

## Model and estimand of the selection sampler

Given the retained effects, [`.selection_graph()`](dot-selection_graph.md) uses Gaussian blocks
with mean $`m`$ and covariance $`C=V+\sum_j D_j K_j D_j`$ over the
integrated sources. For product selection, one block contributes
$`\phi_C(y-m)H(y)/E[H(Y)]`$, where $`H`$ multiplies the publication
weights of eligible rows. Preserve this density for every branch.

## Derivation

1. Require integrated sampling error, unit case powers and at least one
   product selection branch. Retained effects enter `selectedMean`. They
   need not be independent across rows once averaged out.
2. Keep the ordinary sampler if any block exceeds eight rows. Look for
   one five- to eight-row block with correlated `known` errors, without
   a factor or nested representation and with diagonal integrated
   kernels on those rows. Scaling either axis leaves their zeros intact.
3. Only corrected normal groups can opt in. In those groups recheck both
   endpoints in [`exchange_correction()`](rm__sel__exchange_correction.md), including three- and four-row
   siblings. A shared integrated effect in a sibling still enters its full
   covariance. Integrate ineligible corrections.

## What must not change

Use the partition for the fitted likelihood. A prediction or deletion
conditioning set and the location at which a mean is reported do not
define a sampling block.

## Decisions

None recorded

## Checks

* `tests/testthat/test-selection-exchange.R`
* `tests/testthat/test-selection-weights.R`
* `tests/testthat/test-selection-grouped.R`
