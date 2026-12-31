<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Between and within variance multipliers

| | |
| --- | --- |
| Function | `.between_share()` in [R/variance.R](../../R/variance.R) |
| Refers to | none |
| Referred to by | [`.cluster_terms()`](dot-cluster_terms.md), [`.context_distances()`](dot-context_distances.md), [`.latent_cov()`](dot-latent_cov.md) |
| Name also occurs in | `.chart_funnel_bands()`, `.chart_regplot()`, `.cluster_location()`, `.cluster_terms()`, `.context_draws()`, `.fitted_cluster_effects()`, `.jeffreys_factor()`, `.latent_cov()`, `.new_cluster_scores()`, `.prediction_draws()`, `.selection_predict()`, `.z_cluster()`, `.z_cluster_variance()`, `predict.brma()` |

## Model and estimand of the cluster multipliers

For ordinary clusters the between and within multipliers are
$`b=\rho`$ and $`w=1-\rho`$. In the independent product selection
path use the realized repeated-group and singleton contributions.

## Derivation

`.selection_sources()` identifies the repeated grouping by duplicated
levels. Read its column from `.mv_weights()` and in `.within_share()`
read the other column, or return zero if there is no other block.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-declared-priors.R`.
