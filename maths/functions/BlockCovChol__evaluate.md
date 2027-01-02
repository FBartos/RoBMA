<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The total covariance factor

Prepares a dense observation block for [`MvChol::logDensity()`](MvChol__logDensity.md) in [`.covariance_graph()`](dot-covariance_graph.md).

| | |
| --- | --- |
| Function | `BlockCovChol::evaluate()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.covariance_graph()`](dot-covariance_graph.md), [`MvChol::logDensity()`](MvChol__logDensity.md) |
| Referred to by | [`MvChol::logDensity()`](MvChol__logDensity.md), [`rm_mv_terms()`](rm_mv_terms.md) |
| Name also occurs in | `.average_line()`, `.average_rest()`, `.cluster_log_average()`, `.selection_error_integral()`, `.z_unit_rank()`, `update.brma()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/pair_profile.h`, `src/paired.cpp`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_types.h` |

## Model and estimand of the total covariance factor

For a Gaussian block with known sampling covariance `known` and independent
random sources, `rmblockchol` returns packed $`L`$ with
$`LL^\top=M=V+\sum_q w_qD_qK_qD_q`$, where $`D_q`$ contains row SDs.

## Derivation

1. Add `wsi` times `sq[j]` times the kernel entry to each lower entry of
   `known`. A shared `sd` vector supplies every $`D_q`$ when applicable.
2. With $`z=M_{ij}-\sum_{k<j}L_{ik}L_{jk}`$ the diagonal is
   $`\sqrt z`$ and a lower off-diagonal is $`z/L_{jj}`$. Store rows
   consecutively for [`MvChol::logDensity()`](MvChol__logDensity.md).

## What must not change

The observation covariance must be positive definite. A failed pivot
invalidates the factor.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
