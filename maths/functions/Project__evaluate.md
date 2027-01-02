<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A Gaussian random effect

Maps the standard normal coordinates in [`.random_graph()`](dot-random_graph.md) to correlated effects.

| | |
| --- | --- |
| Function | `Project::evaluate()` in [src/selection_jags.cpp](../../src/selection_jags.cpp) |
| Refers to | [`.random_graph()`](dot-random_graph.md) |
| Referred to by | none |
| Name also occurs in | `.average_line()`, `.average_rest()`, `.cluster_log_average()`, `.selection_error_integral()`, `.z_unit_rank()`, `update.brma()`, `src/jeffreys.h`, `src/mv_postfit.cpp`, `src/pair_profile.h`, `src/paired.cpp`, `src/rm_selection_batch.h`, `src/selection_event.h`, `src/selection_integrals.cpp`, `src/selection_jags.cpp`, `src/selection_types.h` |

## Model and estimand of a Gaussian random effect

For a covariance $`S`$ and independent standard normal coordinates
$`z`$, `rmproject` returns a draw $`u\sim N(0,S)`$ for the random graph.

## Derivation

`Gaussian::transform()` applies the lower factor of $`S`$ in
$`u=Lz`$, giving $`E[u]=0`$ and $`E[uu^\top]=LL^\top=S`$.

## What must not change

Allow singular covariance. The prior is on `arg[1]`, so no change of
density or Jacobian is needed.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
