<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent Gaussian blocks

Track possible dependence before evaluating any draw.

| | |
| --- | --- |
| Function | `.dependency_blocks()` in [R/fit.R](../../R/fit.R) |
| Refers to | none |
| Referred to by | [`.sampling_eigen()`](dot-sampling_eigen.md) |
| Name also occurs in | `.block_innovation()`, `.known_block_effects()`, `.linked_effects()`, `.publication_units()`, `.random_constraints()`, `.random_graph()`, `.reconstruct_selection()`, `.resolve()`, `.sampling_eigen()`, `.selection_for_prediction()`, `.selection_frame()`, `.selection_graph()`, `.selection_plan()`, `.selection_z_density()`, `.set_score()` |

## Model and estimand of the covariance partition

For a symmetric adjacency matrix `M` containing all possible nonzero
covariances, find the finest partition with zero covariance between
blocks. The conditional Gaussian joint density factors over those blocks.

## Derivation

Repeatedly adjoin all neighbors of `part` until it is closed. Remove the
connected component from `left` and repeat. A zero coefficient in one
draw cannot split the declared graph.

## Decisions

None recorded

## Checks

`tests/testthat/test-mv-fastpaths.R`
