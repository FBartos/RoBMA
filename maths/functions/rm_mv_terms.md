<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# The joint Gaussian score and deletion moments

Evaluates a complete observation vector or conditions each row on the rest.

| | |
| --- | --- |
| Function | `rm_mv_terms()` in [src/mv_postfit.cpp](../../src/mv_postfit.cpp) |
| Refers to | [`.mv_terms()`](dot-mv_terms.md), [`BlockCovChol::evaluate()`](BlockCovChol__evaluate.md), [`assemble_block_cov()`](assemble_block_cov.md) |
| Referred to by | [`.mv_terms()`](dot-mv_terms.md), [`.selection_deletion()`](dot-selection_deletion.md) |
| Name also occurs in | `.event_regression()`, `.mv_group_scores()`, `.mv_terms()`, `.selection_conditional()`, `src/mv_postfit.cpp`, `src/paired.cpp` |

## Model and estimand of the joint Gaussian score and deletion moments

For one draw, independent blocks have $`Y\sim N(m,M)`$ with `loc`
including any bias shift and `M` from [`assemble_block_cov()`](assemble_block_cov.md).
[`.mv_terms()`](dot-mv_terms.md) requests either the full joint log density or the mean
and variance of each $`Y_i\mid Y_{-i}`$. `.selection_conditional()`
requests the latter for its Gaussian law before publication weighting.

## Derivation

**Step 1.** Factor $`M=LL^\top`$ by `chol_lower()` using the recurrence in
[`BlockCovChol::evaluate()`](BlockCovChol__evaluate.md). Forward substitution on
`res` $`r=y-m`$ gives $`u=L^{-1}r`$. The derivative of this map
has absolute determinant $`1/\prod_j L_{jj}`$. Add to `out_lj`
for each block of size $`k`$

```math
-\tfrac12(k\log(2\pi)+u^\top u)-\sum_j\log L_{jj}.
```

**Step 2.** For deletion form $`Q=L^{-\top}L^{-1}`$. Replacing $`y_i`$ by
$`y_i+h`$ changes the quadratic by $`2h(Qr)_i+h^2 Q_{ii}`$.
Completing the square gives `out_var` $`=1/Q_{ii}`$ and
`out_mean` $`=y_i-(Qr)_i/Q_{ii}`$.

**Step 3.** For two rows the code expands the triangular solves. For one row
nothing remains to condition on. Integer mode two also checks the
reciprocal condition number.

## What must not change

Do not sum row deletion densities to get the joint score. Keep the
original indices when returning conditional moments.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-native-selection.R`
* `tests/testthat/test-maths-likelihood.R`
* `maths/checks/native-gaussian.wl`
