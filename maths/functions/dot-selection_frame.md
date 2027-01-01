<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian sources inside and outside publication selection

Builds the candidate distribution for scoring, prediction and projection.

| | |
| --- | --- |
| Function | `.selection_frame()` in [R/selection-evaluate.R](../../R/selection-evaluate.R) |
| Refers to | [`.bias_shift()`](dot-bias_shift.md), [`rm::reconstruct_retained_block_batch()`](rm__reconstruct_retained_block_batch.md), [`rm::reconstruct_sampling_block_batch()`](rm__reconstruct_sampling_block_batch.md) |
| Referred to by | [`.sampling_deletion()`](dot-sampling_deletion.md), [`.selection_joint()`](dot-selection_joint.md), [`.selection_repetitions()`](dot-selection_repetitions.md), [`.selection_z_density()`](dot-selection_z_density.md), [`rm::reconstruct_retained_block_batch()`](rm__reconstruct_retained_block_batch.md), [`rm::reconstruct_sampling_block_batch()`](rm__reconstruct_sampling_block_batch.md) |
| Name also occurs in | `.conditioned_effects()`, `.effect_law()`, `.fitted_selection()`, `.fitted_sources()`, `.grouped_context()`, `.selection_cluster()`, `.selection_cluster_score()`, `.selection_deletion()`, `.selection_joint()`, `.selection_predict()`, `.selection_tilt()`, `.selection_z_density()`, `.z_conducted_batch()` |

## Model and estimand of the selection frame

At a parameter draw let $`Y=m+\sum_j u_j+e`$ with independent
$`u_j\sim N(0,C_j)`$, $`e\sim N(0,V)`$ and regression mean $`m`$
including any active bias shift. For the declared retained sources
$`R`$, the candidate law before publication is

```math
Y\mid u_R\sim N(m+\sum_{j\in R}u_j,\sum_{j\notin R}C_j).
```

Here the sum includes the sampling source with covariance $`V`$
according to its own role. Return this law and its source components.

## Derivation

**Step 1.** `.covariance_slice()` expands a block as `fixed` plus contributions
from its kernels. For owner $`j`$, scales $`d_j`$ and weights
$`w_l`$, each entry is

```math
(C_j)_{ab}=d_{ja}d_{jb}\sum_{l:\mathrm{owner}(l)=j}w_l(K_l)_{ab}.
```

Use the common `tau` or that owner's scales. In the cluster model the
identity and same-cluster kernels have weights $`1-\rho,\rho`$.

**Step 2.** Retained blocks use fitted innovations or fresh standard normals.
A membership index repeats the group innovation. A group factor
first correlates those innovations. For coefficient blocks correlate
groups by `cf$L`, apply the coefficient covariance root within group,
and map coefficients through `cf$Z` and row scales. A diagonal group
kernel supplies its own SD. [`reconstruct_retained_block_batch()`](rm__reconstruct_retained_block_batch.md)
applies the triangular root for general blocks or coefficient vectors.

**Step 3.** Add retained effects to `location` for `latent_location`, then apply
[`.bias_shift()`](dot-bias_shift.md) for `mean`. Sum integrated random covariances into `G`.
With integrated sampling use `total` $`=G+V`$. With retained sampling
use `G` and add the error from [`reconstruct_sampling_block_batch()`](rm__reconstruct_sampling_block_batch.md)
to `mean`. `skip_reconstruction` leaves that addition to the caller.

## What must not change

Keep fitted innovations aligned with their original coordinates.
The complete $`V`$ belongs to one role. Its factorization does not
change which variables the publication law conditions on.

## Decisions

None recorded

## Checks

`tests/testthat/test-selection-predictions.R` and `tests/testthat/test-maths-reconstruction.R`.
