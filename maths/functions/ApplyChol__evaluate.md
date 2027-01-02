<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The retained Gaussian innovation

Applies a packed factor to one set of innovations in [`.selection_graph()`](dot-selection_graph.md).

| | |
| --- | --- |
| Function | `ApplyChol::evaluate()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.selection_graph()`](dot-selection_graph.md), [`BlockChol::evaluate()`](BlockChol__evaluate.md) |
| Referred to by | [`BlockChol::evaluate()`](BlockChol__evaluate.md) |
| Name also occurs in | `.average_line()`, `.average_rest()`, `.cluster_log_average()`, `.selection_error_integral()`, `.z_unit_rank()`, `update.brma()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/pair_profile.h`, `src/paired.cpp`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_types.h` |

## Model and estimand of the retained Gaussian innovation

Given packed factor $`L`$, `rmapply` returns $`Lz`$. For raw
$`z\sim N(0,I)`$ this has covariance $`LL^\top`$. For dependent
groups, the coefficient factor acts on already correlated rows.

## Derivation

**Step 1.** Row $`i`$ begins at zero-based offset $`i(i+1)/2`$, so `acc` is
$`\sum_{j=0}^i L_{ij}z_j`$.

**Step 2.** Apply $`L_G`$ to columns of an independent standard normal matrix
$`A`$, then $`L_C`$ to each resulting row. Independence gives
the row covariance before external scaling.

```math
B=L_G A L_C^\top,\qquad \operatorname{Cov}(B_{g,\cdot},B_{h,\cdot})=(L_G L_G^\top)_{gh} L_C L_C^\top.
```

## What must not change

Keep the factor order of [`BlockChol::evaluate()`](BlockChol__evaluate.md). Only raw innovations
carry independent standard normal priors.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
