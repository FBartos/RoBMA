<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The retained covariance factor

Factors the retained kernels of [`.selection_graph()`](dot-selection_graph.md) for reuse across innovations.

| | |
| --- | --- |
| Function | `BlockChol::evaluate()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.selection_graph()`](dot-selection_graph.md), [`ApplyChol::evaluate()`](ApplyChol__evaluate.md) |
| Referred to by | [`ApplyChol::evaluate()`](ApplyChol__evaluate.md) |
| Name also occurs in | `.average_line()`, `.average_rest()`, `.cluster_log_average()`, `.selection_error_integral()`, `.z_unit_rank()`, `update.brma()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/pair_profile.h`, `src/paired.cpp`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_types.h` |

## Model and estimand of the retained covariance factor

In the selection graph the covariance of a retained Gaussian source
before row scaling is $`S=\sum_q w_q K_q`$. `rmchol` returns a packed
lower triangle $`L`$ with $`LL^\top=S`$ for [`ApplyChol::evaluate()`](ApplyChol__evaluate.md).

## Derivation

**Step 1.** Accumulate `wq` times each column-major kernel `Kq` in lower rows.

**Step 2.** Solving $`S_{ij}=\sum_{k\le j}L_{ik}L_{jk}`$ for $`i\ge j`$ gives

```math
z=S_{ij}-\sum_{k<j}L_{ik}L_{jk},\qquad L_{jj}=\sqrt{z}\ (i=j),\qquad L_{ij}=z/L_{jj}\ (i>j,\ L_{jj}>0).
```

**Step 3.** At a zero pivot the remaining conditional covariances must vanish by
positive semidefiniteness. Use a zero column there, testing `z` on
the scale of the original marginal SD product.

## What must not change

A zero conditional variance is a deterministic constraint. Do not add a ridge.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
