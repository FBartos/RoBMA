<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sampling constraints by covariance block

| | |
| --- | --- |
| Function | `.sampling_eigen()` in [R/request.R](../../R/request.R) |
| Refers to | [`.dependency_blocks()`](dot-dependency_blocks.md), [`.rotated_graph()`](dot-rotated_graph.md) |
| Referred to by | none |
| Name also occurs in | `.mv_plan()`, `.rotated_graph()`, `.sampling_constraints()` |

## Model and estimand of the sampling null space

For sampling error $`e\sim N(0,V)`$, a contrast $`n^\top e`$
vanishes almost surely exactly when $`n^\top Vn=0`$.

## Derivation

Diagonalize each [`.dependency_blocks()`](dot-dependency_blocks.md) submatrix separately.
For a unit eigenvector the variance is its eigenvalue. Classify
values at most $`10^{-10}`$ times the block maximum as zero.
`.sampling_constraints()` selects the matching columns, and
`.constrained_rows()` selects rows with squared norm above $`10^{-16}`$.

## What must not change

The threshold applies within each block. [`.rotated_graph()`](dot-rotated_graph.md) uses
these thresholded eigenvalues when the plan flags singularity.

## Decisions

None recorded

## Checks

`tests/testthat/test-redundant-estimates.R` and `tests/testthat/test-maths-declared-priors.R`.
