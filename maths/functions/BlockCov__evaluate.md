<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The candidate covariance matrix

Assembles the total covariance for [`.selection_graph()`](dot-selection_graph.md) when sampling is integrated.

| | |
| --- | --- |
| Function | `BlockCov::evaluate()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.selection_graph()`](dot-selection_graph.md) |
| Referred to by | none |
| Name also occurs in | `.average_line()`, `.average_rest()`, `.cluster_log_average()`, `.selection_error_integral()`, `.z_unit_rank()`, `update.brma()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/pair_profile.h`, `src/paired.cpp`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_types.h` |

## Model and estimand of the candidate covariance matrix

`rmblockcov` returns the unselected covariance $`M`$ conditional on
retained effects, with sampling covariance `known` and integrated kernel
terms `K` scaled by `w` and row SDs `sd`.

## Derivation

Adding covariances of independent sources and scaling both axes gives

```math
M_{ij}=V_{ij}+\sum_q w_q s_{qi}s_{qj}K_{q,ij}.
```

A scalar SD gives `ws2` $`=w_qs^2`$. A common vector supplies all
kernels, otherwise `per_kernel` selects the owning vector.

## What must not change

Keep the full matrix in column order. Signed basis terms can enter a
valid covariance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
