<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Determinant and quadratic correction for grouped normals

The grouped Gaussian likelihood uses `cholesky()` and `solve()` on
the smaller matrix left after eliminating independent groups.

| | |
| --- | --- |
| Function | `robma::tiled::cholesky()` in [src/tiled_matrix.h](../../src/tiled_matrix.h) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.location_transport()`, `src/selection_jags.cpp`, `src/tiled_matrix.h` |

## Model and estimand of the grouped correction

For residual $`r\sim N(0,A+SCS^\top)`$ let $`C=FF^\top`$,
$`U=SF`$, $`B=I+U^\top A^{-1}U`$ and $`u=U^\top A^{-1}r`$.
The target log density for $`m`$ rows is

```math
-\tfrac12[m\log(2\pi)+\log|A|+\log|B|+r^\top A^{-1}r-u^\top B^{-1}u].
```

## Derivation

1. In the latent representation $`r\mid z\sim N(Uz,A)`$,
   $`z\sim N(0,I)`$, the terms involving $`z`$ in the quadratic are
   $`z^\top Bz-2z^\top u`$. Completing the square subtracts
   $`u^\top B^{-1}u`$ and integration gives $`|B|^{-1/2}`$.
   With invertible $`C`$, using group effects directly replaces
   $`B,u`$ by $`C^{-1}+S^\top A^{-1}S,S^\top A^{-1}r`$
   and adds $`\log|C|`$ to the log determinant.
2. Write the input matrix as $`LL^\top`$. `product()` subtracts prior
   panels via the update $`T_{ij}=B_{ij}-\sum_{k<j}L_{ik}L_{jk}^\top`$.
   Factor $`T_{jj}`$ by positive square roots and use `solve_tile()`
   for $`L_{ij}=T_{ij}L_{jj}^{-\top}`$ below it.
3. `logdet` sums $`2\log L_{ii}`$. Forward substitution in `solve()`
   overwrites `u` by $`L^{-1}u`$ and returns its squared norm.

## What must not change

Exclude padding from pivots and sums. A nonpositive pivot fails.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mv-fastpaths.R`
